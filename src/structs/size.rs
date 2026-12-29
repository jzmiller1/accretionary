//! How large a body of a given mass is.

use crate::consts::*;
use crate::utils::interpolate;

/// Radius in Earths of solid bodies, by mass in Earths: rock and iron as in the Earth (67% and 33%),
/// and half ice, half rock.
///
/// Table 1 of Fortney, Marley and Barnes (2007), ApJ 659, 1661. The paper gives masses rounded to
/// half a decade; the exact steps are used here.
const SOLID: [(f64, f64, f64); 10] = [
    (0.01, 0.24, 0.33),
    (0.031_622_8, 0.34, 0.48),
    (0.1, 0.50, 0.69),
    (0.316_228, 0.71, 0.97),
    (1.0, 1.00, 1.36),
    (3.162_28, 1.36, 1.85),
    (10.0, 1.80, 2.48),
    (31.622_8, 2.31, 3.23),
    (100.0, 2.84, 4.03),
    (316.228, 3.29, 4.67),
];

/// Radius in Earths of a body without a thick envelope of gas, of this mass in Earths.
///
/// `icy` bodies are half ice, which is a rule of thumb: Ganymede, Callisto and Titan are about that,
/// Pluto and Triton have less. Below 0.01 Earths pressure no longer matters, so density is constant.
pub fn solid_radius(earth_masses: f64, icy: bool) -> f64 {
    let (lightest, rock, ice) = SOLID[0];
    if earth_masses < lightest {
        return if icy { ice } else { rock } * (earth_masses / lightest).cbrt();
    }
    let radii = SOLID
        .iter()
        .map(|&(mass, rock, ice)| (mass, if icy { ice } else { rock }.ln()));
    interpolate(radii, earth_masses).exp()
}

/// Bodies that formed beyond the snow line, in Dole's second and third zones, hold ice.
fn holds_ice(orbit_zone: i32) -> bool {
    orbit_zone > 1
}

/// Radius in km of a solid body of this mass in solar masses.
pub fn solid_radius_km(mass: f64, orbit_zone: i32) -> f64 {
    let earth_masses = mass * EARTH_MASSES_PER_SOLAR_MASS;
    solid_radius(earth_masses, holds_ice(orbit_zone)) * EARTH_RADIUS_IN_KM
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solid_bodies_are_as_large_as_the_real_ones() {
        // Mass and radius in Earths. Mercury is left out: 70% of it is iron.
        for (name, mass, radius, icy) in [
            ("Moon", 0.0123, 0.273, false),
            ("Mars", 0.1074, 0.532, false),
            ("Venus", 0.815, 0.950, false),
            ("Earth", 1.0, 1.0, false),
            ("Ganymede", 0.0248, 0.413, true),
            ("Callisto", 0.0180, 0.378, true),
            ("Titan", 0.0225, 0.404, true),
        ] {
            let ours = solid_radius(mass, icy);
            assert!((ours / radius - 1.0).abs() < 0.08, "{name}: {ours}");
        }
    }

    /// An independent check: table 2 of Zeng, Sasselov and Jacobsen (2016), ApJ 819, 127. The
    /// columns are 30% iron and 50% water. Its water planets are up to 10% smaller.
    #[test]
    fn agrees_with_another_model_of_planet_interiors() {
        for (mass, rock, half_water) in [
            (0.125, 0.547, 0.697),
            (0.5, 0.823, 1.039),
            (1.0, 1.005, 1.27),
            (2.0, 1.22, 1.54),
            (4.0, 1.47, 1.85),
            (8.0, 1.75, 2.21),
            (16.0, 2.06, 2.61),
        ] {
            let ratio = solid_radius(mass, false) / rock;
            assert!((ratio - 1.0).abs() < 0.04, "{mass} rock: {ratio}");
            let ratio = solid_radius(mass, true) / half_water;
            assert!((ratio - 1.0).abs() < 0.11, "{mass} ice: {ratio}");
        }
    }

    #[test]
    fn heavier_solid_bodies_are_larger() {
        for icy in [false, true] {
            let (mut mass, mut last) = (1e-12, 0.0);
            while mass < 3000.0 {
                let now = solid_radius(mass, icy);
                assert!(now > last && now.is_finite(), "{mass}: {now} after {last}");
                last = now;
                mass *= 1.03;
            }
        }
    }
}
