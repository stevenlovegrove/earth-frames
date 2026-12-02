# earth-frames

An ellipsoid of revolution and the frames of a place on it: geodetic coordinates, ECEF, and east-north-up.
In `f64`, with no dependencies, so that anything that needs to say where on the Earth (or the Moon) a thing
is can share one statement of it.

```rust
use earth_frames::{east_north_up, Ellipsoid, Geodetic};

let e = Ellipsoid::WGS84;
let place = Geodetic::from_degrees(37.62, -122.38, 4.0);
let ecef_m = e.ecef(place);                  // [x, y, z], metres
let back = e.geodetic(ecef_m);               // the place again
let rows = east_north_up(place.lat_rad, place.lon_rad);   // rows · v takes an ECEF vector to east, north, up
```

## Conventions

- Lengths are metres, angles radians.
- ECEF is right-handed: x through the equator at longitude 0, z through the north pole.
- Latitude is geodetic, north positive; longitude east positive; height along the ellipsoid's normal.
- A local level frame is east, north, up, in that order.

An `Ellipsoid` is a shape (`WGS84`, `GRS80`, `sphere(r)`, or any radius and flattening), not a datum. Which
terrestrial frame an ECEF position is in is for whoever holds it to say.

## License

MIT or Apache-2.0, at your option.
