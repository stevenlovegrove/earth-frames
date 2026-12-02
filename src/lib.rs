//! An ellipsoid of revolution and the frames of a place on it.
//!
//! The one home of the conversions between geodetic coordinates, ECEF and a
//! place's local level frame, for whatever needs them: a receiver's fix, a
//! map's tiles, a camera over a globe. In `f64`, with no dependencies.
//!
//! Conventions, everywhere:
//!
//! - Lengths are metres, angles radians.
//! - ECEF is right-handed: x through the equator at longitude 0, z through
//!   the north pole. Positions are `[x, y, z]`.
//! - Latitude is geodetic (the angle of the ellipsoid's normal to the
//!   equator's plane), north positive. Longitude is east positive. Height is
//!   along the normal, above the ellipsoid.
//! - A local level frame is east, north, up, in that order.
//!
//! An ellipsoid says a shape, not a datum: which frame an ECEF position is
//! in (an ITRF realisation, WGS 84 of some week) is for whoever holds the
//! position to say.

/// An ellipsoid of revolution about ECEF's z: its equatorial radius and
/// flattening.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ellipsoid {
    /// The semi-major axis (the equatorial radius), metres.
    pub a_m: f64,
    /// The flattening, `(a − b) / a`: 0 for a sphere.
    pub f: f64,
}

/// A place by geodetic latitude, longitude and height above an ellipsoid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Geodetic {
    /// Geodetic latitude, radians, north positive.
    pub lat_rad: f64,
    /// Longitude, radians, east positive.
    pub lon_rad: f64,
    /// Height above the ellipsoid along its normal, metres.
    pub h_m: f64,
}

impl Geodetic {
    pub const fn new(lat_rad: f64, lon_rad: f64, h_m: f64) -> Self {
        Self { lat_rad, lon_rad, h_m }
    }

    /// From latitude and longitude in degrees.
    pub fn from_degrees(lat_deg: f64, lon_deg: f64, h_m: f64) -> Self {
        Self::new(lat_deg.to_radians(), lon_deg.to_radians(), h_m)
    }
}

impl Ellipsoid {
    /// WGS 84's defining parameters.
    pub const WGS84: Self = Self { a_m: 6_378_137.0, f: 1.0 / 298.257_223_563 };
    /// GRS 80's, which the ITRF and most national frames use: the same
    /// radius, and a polar radius a tenth of a millimetre shorter.
    pub const GRS80: Self = Self { a_m: 6_378_137.0, f: 1.0 / 298.257_222_101 };

    /// A sphere of a radius.
    pub const fn sphere(radius_m: f64) -> Self {
        Self { a_m: radius_m, f: 0.0 }
    }

    /// The semi-minor axis (the polar radius), metres.
    pub fn b_m(&self) -> f64 {
        self.a_m * (1.0 - self.f)
    }

    /// The square of the first eccentricity.
    pub fn e2(&self) -> f64 {
        self.f * (2.0 - self.f)
    }

    /// The radius of curvature in the prime vertical at a latitude: the
    /// length of the normal from the ellipsoid to ECEF's z axis, metres.
    pub fn prime_vertical_radius_m(&self, lat_rad: f64) -> f64 {
        let sl = lat_rad.sin();
        self.a_m / (1.0 - self.e2() * sl * sl).sqrt()
    }

    /// The radius of curvature in the meridian at a latitude, metres: an arc of a meridian is this times the change
    /// of latitude. (An arc of a parallel is the prime vertical's radius times cos φ times the change of longitude.)
    pub fn meridional_radius_m(&self, lat_rad: f64) -> f64 {
        let sl = lat_rad.sin();
        let w2 = 1.0 - self.e2() * sl * sl;
        self.a_m * (1.0 - self.e2()) / (w2 * w2.sqrt())
    }

    /// The ECEF position of a place.
    pub fn ecef(&self, g: Geodetic) -> [f64; 3] {
        let (sl, cl) = g.lat_rad.sin_cos();
        let (so, co) = g.lon_rad.sin_cos();
        let e2 = self.e2();
        let n = self.a_m / (1.0 - e2 * sl * sl).sqrt();
        [(n + g.h_m) * cl * co, (n + g.h_m) * cl * so, (n * (1.0 - e2) + g.h_m) * sl]
    }

    /// The place an ECEF position is. Tested against [`Ellipsoid::ecef`] to
    /// a micrometre of height and 10⁻¹¹ rad of latitude, from a few
    /// kilometres below the surface to a navigation satellite's height.
    /// Longitude is 0 on the axis, and latitude 0 at the centre.
    pub fn geodetic(&self, ecef_m: [f64; 3]) -> Geodetic {
        let [x, y, z] = ecef_m;
        let p = x.hypot(y);
        let lon = if p > 0.0 { y.atan2(x) } else { 0.0 };
        let e2 = self.e2();
        // Fixed point on zk = z + e² N sin(lat): the height of the point
        // above where its normal meets the axis. It converges in a few
        // rounds anywhere from the centre outward; a sphere's at once.
        let mut zk = z;
        let mut n = self.a_m;
        for _ in 0..24 {
            let sl = zk / p.hypot(zk).max(f64::MIN_POSITIVE);
            n = self.a_m / (1.0 - e2 * sl * sl).sqrt();
            let next = z + e2 * n * sl;
            let moved = (next - zk).abs();
            zk = next;
            if moved < 1e-9 {
                break;
            }
        }
        let lat = if p > 0.0 || zk != 0.0 { zk.atan2(p) } else { 0.0 };
        Geodetic { lat_rad: lat, lon_rad: lon, h_m: p.hypot(zk) - n }
    }

    /// The unit normal of the ellipsoid below (or above) an ECEF position,
    /// outward: the local "up" there.
    pub fn up(&self, ecef_m: [f64; 3]) -> [f64; 3] {
        let g = self.geodetic(ecef_m);
        east_north_up(g.lat_rad, g.lon_rad)[2]
    }
}

/// The rows east, north and up of a place's local level frame, in ECEF:
/// `rows · v` takes an ECEF vector to east, north, up. They depend on the
/// latitude and longitude alone (the latitude being geodetic, the up row is
/// the ellipsoid's normal whatever the ellipsoid).
pub fn east_north_up(lat_rad: f64, lon_rad: f64) -> [[f64; 3]; 3] {
    let (sl, cl) = lat_rad.sin_cos();
    let (so, co) = lon_rad.sin_cos();
    [[-so, co, 0.0], [-sl * co, -sl * so, cl], [cl * co, cl * so, sl]]
}

/// An ECEF vector as east, north, up at a place: [`east_north_up`]'s rows
/// applied to it.
pub fn enu_from_ecef(lat_rad: f64, lon_rad: f64, v_ecef: [f64; 3]) -> [f64; 3] {
    let r = east_north_up(lat_rad, lon_rad);
    [0, 1, 2].map(|k| r[k][0] * v_ecef[0] + r[k][1] * v_ecef[1] + r[k][2] * v_ecef[2])
}

/// An east, north, up vector at a place as ECEF: the transpose of
/// [`east_north_up`]'s rows applied to it.
pub fn ecef_from_enu(lat_rad: f64, lon_rad: f64, v_enu: [f64; 3]) -> [f64; 3] {
    let r = east_north_up(lat_rad, lon_rad);
    [0, 1, 2].map(|k| r[0][k] * v_enu[0] + r[1][k] * v_enu[1] + r[2][k] * v_enu[2])
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI};

    const SHAPES: [Ellipsoid; 4] = [
        Ellipsoid::WGS84,
        Ellipsoid::GRS80,
        Ellipsoid::sphere(6_371_000.0),
        // The Moon's reference sphere, and something flatter than any planet
        // a map is made of, so that nothing leans on the Earth's numbers.
        Ellipsoid { a_m: 1_737_400.0, f: 0.05 },
    ];

    /// `geodetic` undoes `ecef`, for each shape, from below the surface to
    /// a navigation satellite's height, at the equator, near a pole and on
    /// it, and either side of the antimeridian.
    #[test]
    fn geodetic_and_ecef_are_inverses() {
        for e in SHAPES {
            for &(lat, lon, h) in &[
                (0.0, 0.0, 0.0),
                (0.6565, -2.1293, 30.0),
                (-1.2, 3.0, 8848.0),
                (1.5706, 0.3, -100.0),
                (0.3, 1.0, 20_200_000.0),
                (-0.9, PI - 1e-9, 500.0),
                (0.9, -PI + 1e-9, -4000.0),
                (FRAC_PI_2, 0.0, 12.0),
                (-FRAC_PI_2, 0.0, 12.0),
            ] {
                let back = e.geodetic(e.ecef(Geodetic::new(lat, lon, h)));
                assert!((back.lat_rad - lat).abs() < 1e-11, "{e:?} {lat} {lon} {h}: {back:?}");
                assert!((back.h_m - h).abs() < 1e-6, "{e:?} {lat} {lon} {h}: {back:?}");
                // On the axis a longitude says nothing, and 0 is given.
                if lat.abs() < FRAC_PI_2 {
                    assert!((back.lon_rad - lon).abs() < 1e-11, "{e:?} {lat} {lon} {h}: {back:?}");
                }
            }
        }
    }

    /// The equator and the poles are at the radii each ellipsoid publishes
    /// (b to the tenth of a millimetre the two differ by).
    #[test]
    fn the_equator_and_the_poles_are_where_the_ellipsoid_says() {
        for (e, b) in [(Ellipsoid::WGS84, 6_356_752.314_245), (Ellipsoid::GRS80, 6_356_752.314_140)] {
            assert!((e.b_m() - b).abs() < 1e-5, "{e:?}");
            let equator = e.ecef(Geodetic::new(0.0, 0.0, 0.0));
            assert!((equator[0] - e.a_m).abs() < 1e-6 && equator[1] == 0.0 && equator[2] == 0.0);
            let east = e.ecef(Geodetic::new(0.0, FRAC_PI_2, 0.0));
            assert!(east[0].abs() < 1e-6 && (east[1] - e.a_m).abs() < 1e-6);
            let north = e.ecef(Geodetic::new(FRAC_PI_2, 0.0, 0.0));
            assert!((north[2] - b).abs() < 1e-5 && north[0].abs() < 1e-6);
            let south = e.ecef(Geodetic::new(-FRAC_PI_2, 0.0, 0.0));
            assert!((south[2] + b).abs() < 1e-5);
        }
    }

    /// A point of the surface satisfies the ellipsoid's own equation,
    /// x²/a² + y²/a² + z²/b² = 1: another statement of the shape than the
    /// prime vertical radius `ecef` is written with.
    #[test]
    fn a_place_at_no_height_is_on_the_quadric() {
        for e in SHAPES {
            for i in -8..=8 {
                for j in -8..8 {
                    let g = Geodetic::new(i as f64 * FRAC_PI_2 / 8.0, j as f64 * PI / 8.0, 0.0);
                    let [x, y, z] = e.ecef(g);
                    let q = (x * x + y * y) / (e.a_m * e.a_m) + z * z / (e.b_m() * e.b_m());
                    assert!((q - 1.0).abs() < 1e-14, "{e:?} {g:?}: {q}");
                }
            }
        }
    }

    /// On a sphere geodetic latitude is geocentric, and height is the
    /// distance from the centre less the radius: by `asin` and a norm,
    /// another method than the iteration.
    #[test]
    fn a_sphere_s_coordinates_are_spherical() {
        let e = Ellipsoid::sphere(1_737_400.0);
        for &p in &[[1.0e6_f64, 2.0e6, 3.0e6], [-4.0e5, 1.0e3, -1.7e6], [0.0, 0.0, 2.0e6], [3.0e6, -3.0e6, 0.0]] {
            let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
            let g = e.geodetic(p);
            assert!((g.lat_rad - (p[2] / r).asin()).abs() < 1e-12, "{p:?} {g:?}");
            assert!((g.h_m - (r - e.a_m)).abs() < 1e-8, "{p:?} {g:?}");
        }
    }

    /// Up is the direction a height moves a point, north the direction a
    /// latitude does, east a longitude: each by a central difference of
    /// `ecef`, another method than the rows' closed form. And the rows are
    /// orthonormal and right-handed, and the two conversions undo each other.
    #[test]
    fn the_local_frame_is_where_ecef_moves() {
        let unit = |a: [f64; 3], b: [f64; 3]| {
            let v = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            [v[0] / n, v[1] / n, v[2] / n]
        };
        let d = 1e-7;
        for e in SHAPES {
            for &(lat, lon, h) in &[(0.7, -2.0, 100.0), (-1.3, 0.4, 5000.0), (0.0, 3.0, 0.0)] {
                let at = |lat, lon, h| e.ecef(Geodetic::new(lat, lon, h));
                let want = [
                    unit(at(lat, lon - d, h), at(lat, lon + d, h)),
                    unit(at(lat - d, lon, h), at(lat + d, lon, h)),
                    unit(at(lat, lon, h - 1.0), at(lat, lon, h + 1.0)),
                ];
                let rows = east_north_up(lat, lon);
                for k in 0..3 {
                    for i in 0..3 {
                        assert!((rows[k][i] - want[k][i]).abs() < 1e-8, "{e:?} {k} {i}: {rows:?} {want:?}");
                    }
                    let mut axis = [0.0; 3];
                    axis[k] = 1.0;
                    let v = ecef_from_enu(lat, lon, axis);
                    for i in 0..3 {
                        assert!((v[i] - rows[k][i]).abs() < 1e-15);
                    }
                    let back = enu_from_ecef(lat, lon, v);
                    for i in 0..3 {
                        assert!((back[i] - axis[i]).abs() < 1e-15);
                    }
                }
                // East cross north is up.
                let (a, b, c) = (rows[0], rows[1], rows[2]);
                let cross = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
                for i in 0..3 {
                    assert!((cross[i] - c[i]).abs() < 1e-15);
                }
                let up = e.up(at(lat, lon, h));
                for i in 0..3 {
                    assert!((up[i] - c[i]).abs() < 1e-11, "{e:?}: {up:?} {c:?}");
                }
            }
        }
    }

    /// The radii of curvature are what arcs measure: a small step of latitude moves a place by the meridional
    /// radius times the step, and a small step of longitude by the prime vertical's times cos φ times the step, by
    /// `ecef` and a chord. At the equator and the pole they are the values the ellipsoid's axes give
    /// (b²/a and a; a²/b for both).
    #[test]
    fn the_radii_of_curvature_are_what_arcs_measure() {
        let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
        let d = 1e-6;
        for e in SHAPES {
            for lat in [-1.4_f64, -0.6, 0.0, 0.3, 1.0, 1.5] {
                let at = |lat, lon| e.ecef(Geodetic::new(lat, lon, 0.0));
                let north = dist(at(lat - d, 0.2), at(lat + d, 0.2)) / (2.0 * d);
                let east = dist(at(lat, 0.2 - d), at(lat, 0.2 + d)) / (2.0 * d);
                assert!((north / e.meridional_radius_m(lat) - 1.0).abs() < 1e-8, "{e:?} {lat}: {north}");
                assert!((east / (e.prime_vertical_radius_m(lat) * lat.cos()) - 1.0).abs() < 1e-8, "{e:?} {lat}: {east}");
            }
            let (a, b) = (e.a_m, e.b_m());
            assert!((e.meridional_radius_m(0.0) / (b * b / a) - 1.0).abs() < 1e-14);
            assert!((e.prime_vertical_radius_m(0.0) / a - 1.0).abs() < 1e-14);
            assert!((e.meridional_radius_m(FRAC_PI_2) / (a * a / b) - 1.0).abs() < 1e-12);
            assert!((e.prime_vertical_radius_m(FRAC_PI_2) / (a * a / b) - 1.0).abs() < 1e-12);
        }
    }

    /// The centre and the axis give numbers, not NaN.
    #[test]
    fn the_centre_and_the_axis_are_finite() {
        for e in SHAPES {
            for p in [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, -7.0e6], [1.0, 0.0, 0.0]] {
                let g = e.geodetic(p);
                assert!(g.lat_rad.is_finite() && g.lon_rad.is_finite() && g.h_m.is_finite(), "{e:?} {p:?} {g:?}");
            }
        }
    }
}
