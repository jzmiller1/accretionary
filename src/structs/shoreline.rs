//! Which rocky bodies keep an atmosphere.
//!
//! Berta-Thompson et al., "The 3D Cosmic Shoreline for Nurturing Planetary Atmospheres",
//! <https://doi.org/10.3847/1538-4357/ae77fd>, read as arXiv 2507.02136v2: equations 2 and 4, with their main
//! fit. By temperature that leaves out only worlds hot enough to have seas of magma. The Solar System is in it, moons and
//! dwarf planets too, so that this gets those right shows only that it was copied right. Without the cold
//! worlds the paper finds much the same slopes, 6.3 and 1.27.
//!
//! This is the chance of holding on to gas at all. Whether a world then has air to speak of is up to
//! `climate`: gas may freeze out, or be thinner than `THINNEST_AIR`.
//!
//! It builds on Zahnle and Catling (2017), ApJ 843, 122.

/// Starlight, in units of what Earth gets, at which half of planets with Earth's escape velocity keep
/// air around a star like the Sun: 10^2.62.
const EARTH_SHORELINE: f64 = 416.9;

/// How fast the limit grows with escape velocity, and with the star's luminosity.
const ESCAPE_POWER: f64 = 5.9;
const LUMINOSITY_POWER: f64 = 1.17;

/// Width of the change from air to none, in log10 of starlight: exp(-1.40).
const WIDTH: f64 = 0.247;

/// Earth's escape velocity in km/s, as the paper takes it.
const EARTH_ESCAPE: f64 = 11.18;

/// The brightest star the luminosity term is used for, in solar units. The term stands for how much
/// less of a brighter star's light is X-rays and extreme ultraviolet. The planets behind the fit
/// orbit red dwarfs to stars somewhat hotter than the Sun, and hot stars give off much ultraviolet, so the trend is not
/// carried on. This limit is this crate's choice.
const BRIGHTEST: f64 = 5.0;

/// Chance that a rocky body has air. The starlight is in units of what Earth gets, the escape
/// velocity in km/s and the star's luminosity in solar units.
pub fn chance_of_air(starlight: f64, escape_velocity: f64, luminosity: f64) -> f64 {
    let shoreline = EARTH_SHORELINE.log10()
        + ESCAPE_POWER * (escape_velocity / EARTH_ESCAPE).log10()
        + LUMINOSITY_POWER * luminosity.min(BRIGHTEST).log10();
    1.0 / (1.0 + ((starlight.log10() - shoreline) / WIDTH).exp())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn worlds_of_the_solar_system_fall_on_their_side_of_the_shoreline() {
        for (name, starlight, escape, air) in [
            ("Venus", 1.91, 10.36, true),
            ("Earth", 1.0, 11.18, true),
            ("Mars", 0.431, 5.03, true),
            ("Titan", 0.0110, 2.64, true),
            ("Mercury", 6.67, 4.25, false),
            ("Moon", 1.0, 2.38, false),
            ("Ceres", 0.131, 0.51, false),
            ("Vesta", 0.179, 0.36, false),
        ] {
            let chance = chance_of_air(starlight, escape, 1.0);
            assert!(
                if air { chance > 0.9 } else { chance < 0.1 },
                "{name}: {chance}"
            );
        }
        // It is wrong about Ganymede, which has none.
        assert!(chance_of_air(0.0369, 2.74, 1.0) > 0.8);
    }

    #[test]
    fn dim_red_stars_strip_planets() {
        // Earth's twin in the light Earth gets, around a star of 0.1 solar masses.
        assert!(chance_of_air(1.0, 11.18, 1e-3) < 0.5);
        assert!(chance_of_air(1.0, 11.18, 1.0) > 0.99);
        assert_eq!(chance_of_air(9.0, 5.0, 5.0), chance_of_air(9.0, 5.0, 1e5));
    }

    #[test]
    fn a_body_with_no_starlight_or_gravity_has_a_chance_all_the_same() {
        for (light, escape) in [(1e-12, 11.0), (1e9, 1e-6), (1e-12, 1e-6)] {
            assert!((0.0..=1.0).contains(&chance_of_air(light, escape, 1e-9)));
        }
    }
}
