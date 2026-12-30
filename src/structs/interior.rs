//! What the heat inside a rocky body still does.

use crate::consts::FREEZING_POINT_OF_WATER;
use crate::structs::Planetesimal;
use crate::structs::climate::{LIGHTEST_CARBON_CYCLE, normal};

use rand::RngCore;
/// Whether the crust is taken to be made of moving plates, as only Earth's is known to be.
///
/// No theory says which planets have them. This crate's choice is every rocky body with a sea that is heavy enough
/// for the climate model to have plates return its carbon dioxide to the air. Water weakens rock, so that plates
/// can bend and sink: Regenauer-Lieb et al. (2001), Science 294, 578.
fn has_moving_plates(planet: &Planetesimal) -> bool {
    !planet.is_gas_giant
        && planet.earth_masses >= LIGHTEST_CARBON_CYCLE
        && planet.hydrosphere > 0.0
        && planet.surface_temp_kelvin >= FREEZING_POINT_OF_WATER
}

/// Whether volcanoes still give off gas, at more than a tenth of Earth's rate, at this age in years.
///
/// With moving plates they last as long as the star shines on hydrogen: Kite et al. (2009), ApJ 700, 1732. Under a crust of one piece, as on
/// Venus and Mars, they stop when the rock's radioactive heat has run down: Unterborn et al. (2022), ApJL 930,
/// L6, have an average and an upper limit for the age of the oldest active planet of a mass, for 1 to 6 Earths.
/// The spread is that of the radioactive metals from star to star, and of how stiff the rock is. This crate uses
/// their formulas for all masses, and a normal distribution.
///
/// Left out: heat from tides, which keeps Io going, and the few volcanoes that outlast the rest.
pub(crate) fn volcanic_activity(planet: &Planetesimal, age: f64, rng: &mut dyn RngCore) -> bool {
    let draw = normal(rng);
    if planet.is_gas_giant {
        return false;
    }
    let average = -7.1 + 8.9 * planet.earth_masses.powf(0.09);
    let upper = -1.7 + 5.4 * planet.earth_masses.powf(0.21);
    // 95% of a normal distribution is within 1.96 standard deviations.
    let last = average + draw * (upper - average) / 1.96;
    has_moving_plates(planet) || age < last * 1.0e9
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::consts::EARTH_MASSES_PER_SOLAR_MASS;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    fn world(earths: f64, sea: f64, temp: f64) -> Planetesimal {
        let mut world = Planetesimal::new(&0.3, &50.0, &mut ChaCha8Rng::seed_from_u64(1));
        world.mass = earths / EARTH_MASSES_PER_SOLAR_MASS;
        (
            world.earth_masses,
            world.hydrosphere,
            world.surface_temp_kelvin,
        ) = (earths, sea, temp);
        world
    }

    /// Share of a thousand such worlds that are active.
    fn active(world: &Planetesimal, age: f64) -> f64 {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let count = (0..1000)
            .filter(|_| volcanic_activity(world, age, &mut rng))
            .count();
        count as f64 / 1000.0
    }

    #[test]
    fn earth_is_active_and_the_moon_mercury_and_mars_are_not() {
        let now = 4.57e9;
        assert_eq!(active(&world(1.0, 0.71, 288.0), now), 1.0);
        assert_eq!(active(&world(0.0123, 0.0, 270.0), now), 0.0);
        assert_eq!(active(&world(0.055, 0.0, 440.0), now), 0.0);
        assert!(active(&world(0.107, 0.0, 210.0), now) < 0.01);
        // Venus has a few volcanoes. Whether it gives off a tenth of Earth's gas is not known.
        assert!(active(&world(0.815, 0.0, 737.0), now) < 0.02);
    }

    /// The paper has 1.8 and 3.7 billion years at 1 Earth, and 3.3 and 6.2 at 6 Earths.
    #[test]
    fn crusts_of_one_piece_stop_when_the_paper_says() {
        for (earths, average, upper) in [(1.0, 1.8e9, 3.7e9), (6.0, 3.36e9, 6.17e9)] {
            let world = world(earths, 0.0, 700.0);
            assert!((active(&world, average) - 0.5).abs() < 0.05);
            assert!((active(&world, upper) - 0.025).abs() < 0.015);
            assert!(active(&world, 1.0e8) > 0.9);
        }
    }

    #[test]
    fn ice_and_light_worlds_have_no_plates_and_giants_no_volcanoes() {
        assert!(!has_moving_plates(&world(1.0, 0.7, 250.0)));
        assert!(!has_moving_plates(&world(0.2, 0.7, 288.0)));
        let mut giant = world(300.0, 0.0, 124.0);
        giant.is_gas_giant = true;
        assert_eq!(active(&giant, 0.0), 0.0);
    }
}
