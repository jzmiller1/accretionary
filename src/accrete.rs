use crate::consts::*;
use crate::events_log::accrete_event::AccreteEvents;
use crate::events_log::event_source::EventSource;
use crate::structs::planetesimal::Planetesimal;
use crate::structs::primary_star::PrimaryStar;
use crate::structs::system::System;
use crate::utils::*;

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

/// ### Configuration:
///
/// **stellar_mass** - Primary star mass in solar masses.
/// *Default: random f64 in a range of 0.6-1.3 (corresponds main sequence spectral classes of F-G-K)*
///
/// **dust_density_coeff** - "A" in Dole's paper, recommended range according to Dole's paper is 0.00125-0.0015, aslo noted that binary stars produced by increasing coeff of dust density in cloud (Formation of Planetary Systems by Aggregation: A Computer Simulation by Stephen H. Dole).
/// *Default: 0.0015*
///
/// **k** - The dust-to-gas ratio 50-100 (dust/gas = K), gas = hydrogen and helium, dust = other. Recommended range: 50.0-100.0
/// *Default: 50.0*
///
/// **cloud_eccentricity** - Initial dust cloud cloud_eccentricity. High eccentricity reduce number of planets. Recommended range: 0.15-0.25.
/// *Default: 0.20*
///
/// **b** - Crit_mass coeff is used as threshold for planet to become gas giant. Recommended range: 1.0e-5 - 1.2e-5
/// *Default: 1.2e-5*
///
/// **post_accretion_intensity** - Amount of random planetesimals that will bomb planets of created system after accretion.
/// *Default: 1000*
///
/// **stellar_luminosity** - Primary star luminosity in solar units.
/// *Default: None, that of a main-sequence star of the same mass*
///
/// **stellar_surface_temp** - Primary star surface temperature in Kelvin.
/// *Default: None, from the luminosity and the radius of a main-sequence star*
///
/// **stellar_age** - Years since the star and its planets formed.
/// *Default: None, the star's hydrogen-burning life, but at most 6 billion years*
///
/// **stellar_initial_mass** - Solar masses the star had when its planets formed, for giants and white dwarfs, which
/// have lost some. Planets then grow around the star it was, and their orbits widen as it gets lighter.
/// *Default: None, the same as `stellar_mass`*
///
/// Parameters specific for standalone planet generation
/// **planet_a** - Planet orbital radius in AU, when it formed.
/// *Default: random f64 in a range of 0.3-50.0*
///
/// **planet_e** - Planet eccentricity
/// *Default: f64 from random_eccentricity function*
///
/// **planet_mass** - Planet mass in **solar** masses, like all masses here. `set_planet_earth_masses` takes Earths.
/// *Default: Random f64, up to 500 Earth masses*
///
/// **events_log** - Optional event log. Set to `Some(vec![])` to record state-transition
/// events (planet creation, coalescence, capture, bombardment, etc.). Recording clones the
/// system, body or dust bands at every step, so it is off by default.
/// *Default: None*
#[derive(Debug, Serialize, Deserialize, Clone)]
pub struct Accrete {
    pub stellar_mass: f64,
    pub stellar_luminosity: Option<f64>,
    pub stellar_surface_temp: Option<f64>,
    pub stellar_age: Option<f64>,
    #[serde(default)]
    pub stellar_initial_mass: Option<f64>,
    pub dust_density_coeff: f64,
    pub k: f64,
    pub cloud_eccentricity: f64,
    pub b: f64,
    pub post_accretion_intensity: u32,
    pub planet_a: f64,
    pub planet_e: f64,
    pub planet_mass: f64,
    pub events_log: Option<AccreteEvents>,
    rng: ChaCha8Rng,
}

impl Default for Accrete {
    fn default() -> Self {
        Self::from_rng(ChaCha8Rng::from_seed(Default::default()))
    }
}

impl Accrete {
    pub fn new(seed: u64) -> Self {
        Self::from_rng(ChaCha8Rng::seed_from_u64(seed))
    }

    fn from_rng(mut rng: ChaCha8Rng) -> Self {
        let random_stellar_mass = rng.gen_range(0.6..1.3);
        let planet_a = rng.gen_range(0.3..50.0);
        let planet_e = random_eccentricity(&mut rng);
        let planet_mass = rng.gen_range(PROTOPLANET_MASS * EARTH_MASSES_PER_SOLAR_MASS..500.0)
            / EARTH_MASSES_PER_SOLAR_MASS;

        Accrete {
            stellar_mass: random_stellar_mass,
            stellar_luminosity: None,
            stellar_surface_temp: None,
            stellar_age: None,
            stellar_initial_mass: None,
            dust_density_coeff: DUST_DENSITY_COEFF,
            k: K,
            cloud_eccentricity: 0.2,
            b: B,
            post_accretion_intensity: 1000,
            planet_a,
            planet_e,
            planet_mass,
            rng,
            events_log: None,
        }
    }

    /// Sets the mass of the planet that `planet` makes, in Earth masses.
    pub fn set_planet_earth_masses(&mut self, earth_masses: f64) {
        self.planet_mass = earth_masses / EARTH_MASSES_PER_SOLAR_MASS;
    }

    /// The star the settings describe.
    ///
    /// # Panics
    ///
    /// If no star is like that: see `PrimaryStar::try_observed` and `with_initial_mass`. So do `planetary_system` and `planet`.
    pub fn star(&self) -> PrimaryStar {
        let star = PrimaryStar::observed(
            self.stellar_mass,
            self.stellar_luminosity,
            self.stellar_surface_temp,
            self.stellar_age,
        );
        match self.stellar_initial_mass.map(|m| star.with_initial_mass(m)) {
            None => star,
            Some(Ok(star)) => star,
            Some(Err(error)) => panic!("{error}"),
        }
    }

    /// Generate planetary system.
    pub fn planetary_system(&mut self) -> System {
        let star = self.star();
        let Accrete {
            dust_density_coeff,
            k,
            cloud_eccentricity,
            b,
            post_accretion_intensity,
            rng,
            events_log,
            ..
        } = self;

        let mut planetary_system =
            System::set_initial_conditions(star, *dust_density_coeff, *k, *cloud_eccentricity, *b);

        planetary_system.event("system_setup", events_log.as_mut());

        planetary_system.distribute_planetary_masses(rng, events_log.as_mut());
        planetary_system.post_accretion(*post_accretion_intensity, rng, events_log.as_mut());
        planetary_system.grow_old();
        planetary_system.process_planets(rng);

        planetary_system.event("planetary_environment_generated", events_log.as_mut());

        planetary_system.event("system_complete", events_log.as_mut());

        planetary_system
    }

    /// Generate planet. It is made even where the star has swallowed all planets: `planetary_system` leaves those out.
    pub fn planet(&mut self) -> Planetesimal {
        let star = self.star();
        let Accrete {
            planet_a,
            planet_e,
            planet_mass,
            post_accretion_intensity,
            rng,
            events_log,
            ..
        } = self;

        Planetesimal::random_planet(
            &star,
            *planet_a,
            *planet_e,
            *planet_mass,
            *post_accretion_intensity,
            rng,
            events_log.as_mut(),
        )
    }
}
