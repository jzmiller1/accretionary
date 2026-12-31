use crate::consts::*;
use crate::structs::{habitable_zone::habitable_zone, main_sequence};

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct PrimaryStar {
    /// Solar masses, now.
    pub stellar_mass: f64,
    /// Solar masses when its planets formed. The same, unless `with_initial_mass` says otherwise.
    pub initial_mass: f64,
    pub stellar_luminosity: f64,
    pub stellar_surface_temp: f64,
    pub stellar_radius_au: f64,
    pub spectral_class: SpectralClass,
    pub bv_color_index: f64,
    pub color: [f64; 3],
    /// Years a star of this mass and light spends burning hydrogen.
    pub main_seq_age: f64,
    /// Years since the star and its planets formed.
    pub age: f64,
    /// Inner and outer edge in AU of the habitable zone for a planet of one Earth mass.
    pub ecosphere: (f64, f64),
}

/// Why no star can be made: what was wrong, and the value given for it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InvalidStar {
    pub what: &'static str,
    pub value: f64,
}

impl std::fmt::Display for InvalidStar {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "not a possible {} of a star: {}", self.what, self.value)
    }
}

impl std::error::Error for InvalidStar {}

impl PrimaryStar {
    /// A main-sequence star, or a brown dwarf, of this mass in solar masses.
    ///
    /// # Panics
    ///
    /// If the mass is not a positive number.
    pub fn new(stellar_mass: f64) -> Self {
        Self::observed(stellar_mass, None, None, None)
    }

    /// A star whose light (solar units), surface temperature (K) or age (years) may be known. What
    /// is not known is that of a main-sequence star of the same mass. Give at least the light and
    /// temperature for giants and other evolved stars.
    ///
    /// An unknown age is the star's hydrogen-burning life, but at most `MAX_SYSTEM_AGE`. The light
    /// and size of brown dwarfs depend on the age, and so do those of stars of less than half a solar mass
    /// in their first billion years. Those of less than 100 million years get what they have at that age,
    /// which is too little.
    ///
    /// # Panics
    ///
    /// If a value is not possible. `try_observed` gives an error instead.
    pub fn observed(
        stellar_mass: f64,
        luminosity: Option<f64>,
        surface_temp: Option<f64>,
        age: Option<f64>,
    ) -> Self {
        match Self::try_observed(stellar_mass, luminosity, surface_temp, age) {
            Ok(star) => star,
            Err(error) => panic!("{error}"),
        }
    }

    /// `observed`, with an error for values that are not possible: a mass, luminosity or temperature
    /// that is not a positive number, or an age that is negative or not a number. So are values so extreme
    /// that nothing finite follows from them.
    pub fn try_observed(
        stellar_mass: f64,
        luminosity: Option<f64>,
        surface_temp: Option<f64>,
        age: Option<f64>,
    ) -> Result<Self, InvalidStar> {
        let positive = |what, value: Option<f64>| match value {
            Some(value) if !(value.is_finite() && value > 0.0) => Err(InvalidStar { what, value }),
            _ => Ok(()),
        };
        positive("mass", Some(stellar_mass))?;
        positive("luminosity", luminosity)?;
        positive("surface temperature", surface_temp)?;
        if let Some(value) = age.filter(|age| !(age.is_finite() && *age >= 0.0)) {
            return Err(InvalidStar { what: "age", value });
        }

        let typical = main_sequence::luminosity(stellar_mass, age.unwrap_or(MAX_SYSTEM_AGE));
        let stellar_luminosity = luminosity.unwrap_or(typical);
        let main_seq_age = main_sequence_age(stellar_mass, typical);
        let age = age.unwrap_or(main_seq_age.min(MAX_SYSTEM_AGE));
        let (stellar_radius_au, stellar_surface_temp) = match surface_temp {
            Some(temp) => (radius_from_light(stellar_luminosity, temp), temp),
            None => {
                let radius = main_sequence::radius_au(stellar_mass, age);
                (radius, stellar_surface_temp(radius, stellar_luminosity))
            }
        };
        let spectral_class = spectral_class(&stellar_surface_temp);
        let bv_color_index = bv_color_index(stellar_surface_temp);
        let color = bv_to_rgb(bv_color_index);
        let ecosphere = habitable_zone(stellar_luminosity, stellar_surface_temp);

        let derived = [
            stellar_luminosity,
            stellar_surface_temp,
            stellar_radius_au,
            main_seq_age,
            ecosphere.0,
            ecosphere.1,
        ];
        if !derived.iter().all(|x| x.is_finite() && *x > 0.0) {
            return Err(InvalidStar {
                what: "mass, with this light and temperature,",
                value: stellar_mass,
            });
        }

        Ok(Self {
            stellar_mass,
            initial_mass: stellar_mass,
            stellar_luminosity,
            main_seq_age,
            age,
            ecosphere,
            stellar_surface_temp,
            stellar_radius_au,
            spectral_class,
            bv_color_index,
            color,
        })
    }

    /// This star, now that it has lost some of the mass it began with: a giant, or what is left of one. Its
    /// planets grow around the star it was, and then move out. See `Planetesimal::widen_orbit`.
    ///
    /// An error if the mass is not a finite number, is less than the star has now, or is so extreme that
    /// nothing finite follows from it.
    pub fn with_initial_mass(self, initial_mass: f64) -> Result<Self, InvalidStar> {
        let light = main_sequence::luminosity(initial_mass, self.age);
        let star = Self {
            initial_mass,
            main_seq_age: main_sequence_age(initial_mass, light),
            ..self
        };
        let derived = [
            initial_mass,
            star.main_seq_age,
            star.formation_luminosity(),
            // How much wider orbits get.
            initial_mass / self.stellar_mass,
        ];
        let possible = derived.iter().all(|x| x.is_finite() && *x > 0.0);
        if possible && initial_mass >= self.stellar_mass {
            Ok(star)
        } else {
            Err(InvalidStar {
                what: "initial mass",
                value: initial_mass,
            })
        }
    }

    /// The light the planets grew in: that of a star of its initial mass at 100 million years, the youngest
    /// modelled, however bright it has become since. It decides which planets could hold on to gas, and which formed with ice.
    ///
    /// Planets form in the first few million years, when stars differ from this. Small ones and brown
    /// dwarfs are much brighter then.
    pub fn formation_luminosity(&self) -> f64 {
        main_sequence::luminosity(self.initial_mass, main_sequence::YOUNGEST)
    }
}

/// Main sequence star age
pub fn main_sequence_age(stellar_mass: f64, stellar_luminosity: f64) -> f64 {
    1.0e10 * stellar_mass / stellar_luminosity
}

/// Radius in AU of a star with this luminosity (solar units) and surface temperature (K), from the
/// [Stefan–Boltzmann law](https://en.wikipedia.org/wiki/Stefan%E2%80%93Boltzmann_law).
pub fn radius_from_light(luminosity: f64, surface_temp: f64) -> f64 {
    let watts = luminosity * WATT_PER_SOLAR_LUMINOSITY;
    (watts / (4.0 * PI * SIGMA)).sqrt() / surface_temp.powi(2) / M_PER_AU
}

/// Star surface temperature in Kelvin, derived from [Stefan–Boltzmann law](https://en.wikipedia.org/wiki/Stefan%E2%80%93Boltzmann_law)
pub fn stellar_surface_temp(radius: f64, luminosity: f64) -> f64 {
    let luminosity_watt = luminosity * WATT_PER_SOLAR_LUMINOSITY;
    let radius_meters = radius * M_PER_AU;
    (luminosity_watt / (4.0 * PI * radius_meters.powf(2.0) * SIGMA)).powf(0.25)
}

/// Star B-V color index
pub fn bv_color_index(stellar_surface_temp: f64) -> f64 {
    (5601.0 / stellar_surface_temp).powf(1.5) - 0.4
}

/// Star RGB color from color index
/// [Reference table](http://www.vendian.org/mncharity/dir3/starcolor/details.html)
/// [StackOverflow](https://stackoverflow.com/questions/21977786/star-b-v-color-index-to-apparent-rgb-color)
pub fn bv_to_rgb(bv: f64) -> [f64; 3] {
    let mut r = 0.0;
    let mut g = 0.0;
    let mut b = 0.0;
    let bv = bv.clamp(-0.4, 2.0);
    let mut t;

    if (-0.40..0.00).contains(&bv) {
        t = (bv + 0.40) / 0.40;
        r = 0.61 + (0.11 * t) + (0.1 * t * t);
    } else if (0.00..0.40).contains(&bv) {
        t = bv / 0.40;
        r = 0.83 + (0.17 * t);
    } else if (0.40..2.10).contains(&bv) {
        r = 1.00;
    }

    if (-0.40..0.00).contains(&bv) {
        t = (bv + 0.40) / 0.40;
        g = 0.70 + (0.07 * t) + (0.1 * t * t);
    } else if (0.00..0.40).contains(&bv) {
        t = bv / 0.40;
        g = 0.87 + (0.11 * t);
    } else if (0.40..1.60).contains(&bv) {
        t = (bv - 0.40) / (1.60 - 0.40);
        g = 0.98 - (0.16 * t);
    } else if (1.60..2.00).contains(&bv) {
        t = (bv - 1.60) / (2.00 - 1.60);
        g = 0.82 - (0.5 * t * t);
    }

    if (-0.40..0.40).contains(&bv) {
        b = 1.00;
    } else if (0.40..1.50).contains(&bv) {
        t = (bv - 0.40) / (1.50 - 0.40);
        b = 1.00 - (0.47 * t) + (0.1 * t * t);
    } else if (1.50..1.94).contains(&bv) {
        t = (bv - 1.50) / (1.94 - 1.50);
        b = 0.63 - (0.6 * t * t);
    }

    [r, g, b]
}

/// Spectral class from temperature
pub fn spectral_class(stellar_surface_temp: &f64) -> SpectralClass {
    match *stellar_surface_temp {
        t if t >= 30000.0 => SpectralClass::O,
        t if (10000.0..30000.0).contains(&t) => SpectralClass::B,
        t if (7500.0..10000.0).contains(&t) => SpectralClass::A,
        t if (6000.0..7500.0).contains(&t) => SpectralClass::F,
        t if (5200.0..6000.0).contains(&t) => SpectralClass::G,
        t if (3700.0..5200.0).contains(&t) => SpectralClass::K,
        t if (2400.0..3700.0).contains(&t) => SpectralClass::M,
        t if (1300.0..2400.0).contains(&t) => SpectralClass::L,
        t if (550.0..1300.0).contains(&t) => SpectralClass::T,
        t if (273.15..550.0).contains(&t) => SpectralClass::Y,
        _ => SpectralClass::Rogue,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn check_sun_temperature() {
        // The nominal solar temperature is 5772 K (IAU 2015 resolution B3).
        let sun = PrimaryStar::new(1.0);
        assert!((sun.stellar_surface_temp - 5772.0).abs() < 2.0, "{sun:?}");
        assert_eq!(sun.spectral_class, SpectralClass::G);
    }

    #[test]
    fn a_red_giant_keeps_the_light_and_temperature_it_was_given() {
        let giant = PrimaryStar::observed(1.0, Some(100.0), Some(4500.0), Some(1.1e10));
        assert_eq!(giant.stellar_luminosity, 100.0);
        assert_eq!(giant.stellar_surface_temp, 4500.0);
        assert_eq!(giant.age, 1.1e10);
        // sqrt(100) times (5772 / 4500) squared.
        let radii = giant.stellar_radius_au / SOLAR_RADIUS;
        assert!((16.3..16.6).contains(&radii), "{radii}");
        // Its hydrogen-burning life is that of the star it was.
        assert_eq!(giant.main_seq_age, PrimaryStar::new(1.0).main_seq_age);
    }

    #[test]
    fn values_no_star_has_are_errors() {
        let nan = f64::NAN;
        for (mass, light, temp, age, what) in [
            (0.0, None, None, None, "mass"),
            (nan, None, None, None, "mass"),
            (1.0, Some(-1.0), None, None, "luminosity"),
            (1.0, Some(f64::INFINITY), None, None, "luminosity"),
            (1.0, None, Some(0.0), None, "surface temperature"),
            (0.05, None, None, Some(-1.0e6), "age"),
            (0.05, None, None, Some(nan), "age"),
            (
                1.0e200,
                None,
                None,
                None,
                "mass, with this light and temperature,",
            ),
            (
                1.0e-200,
                None,
                None,
                None,
                "mass, with this light and temperature,",
            ),
            (
                1.0,
                Some(1.0e300),
                None,
                None,
                "mass, with this light and temperature,",
            ),
        ] {
            let error = PrimaryStar::try_observed(mass, light, temp, age).unwrap_err();
            assert_eq!(error.what, what);
        }
    }

    #[test]
    #[should_panic(expected = "not a possible age of a star: -1")]
    fn settings_no_star_has_say_so() {
        let mut accrete = crate::Accrete::new(1);
        accrete.stellar_age = Some(-1.0);
        accrete.star();
    }

    #[test]
    fn a_star_cannot_have_gained_mass() {
        let star = PrimaryStar::new(1.0);
        for mass in [0.99, 0.0, -1.0, f64::NAN, f64::INFINITY, 1.0e200] {
            assert_eq!(
                star.with_initial_mass(mass).unwrap_err().what,
                "initial mass"
            );
        }
        assert_eq!(star.with_initial_mass(1.0), Ok(star));
    }

    #[test]
    #[should_panic(expected = "not a possible initial mass of a star: 0.5")]
    fn an_initial_mass_no_star_has_says_so() {
        let mut accrete = crate::Accrete::new(1);
        accrete.stellar_mass = 1.0;
        accrete.stellar_initial_mass = Some(0.5);
        accrete.star();
    }

    #[test]
    fn a_brown_dwarf_is_cool_at_any_age() {
        let dwarf = |age| PrimaryStar::observed(0.05, None, None, Some(age));
        for age in [0.0, 1.0e6, 1.0e8] {
            // The cooling law alone would give infinity at birth and 13,700 K at a million years.
            assert_eq!(
                dwarf(age).stellar_luminosity,
                dwarf(1.0e8).stellar_luminosity
            );
            assert!((2450.0..2600.0).contains(&dwarf(age).stellar_surface_temp));
        }
        assert!(dwarf(1.0e9).stellar_luminosity < dwarf(1.0e8).stellar_luminosity);
        // What it was when its planets formed does not depend on how old it is now.
        assert_eq!(
            dwarf(5.0e9).formation_luminosity(),
            dwarf(1.0e8).stellar_luminosity
        );
    }

    /// Once settled, the temperature follows from the light and a fixed radius. The same paper has a fit for
    /// it: Burrows et al. (2001), equation 2.
    #[test]
    fn brown_dwarfs_are_as_hot_as_their_paper_says() {
        for mass in [0.02, 0.03, 0.05, 0.07] {
            for age in [1.0e9, 5.0e9] {
                let theirs = 1550.0 * (1.0e9_f64 / age).powf(0.32) * (mass / 0.05_f64).powf(0.83);
                let ours = PrimaryStar::observed(mass, None, None, Some(age)).stellar_surface_temp;
                assert!(
                    (ours / theirs - 1.0).abs() < 0.13,
                    "{mass} {age}: {ours} {theirs}"
                );
            }
        }
    }

    /// At the join between brown dwarfs and stars. A heavier star used to be up to 13 times dimmer.
    #[test]
    fn planets_of_a_heavier_star_do_not_form_with_more_ice() {
        let mut last = 0.0;
        for step in 0..=20 {
            let star = PrimaryStar::new(0.068 + 0.001 * f64::from(step));
            let snow_line = 4.0 * star.formation_luminosity().sqrt();
            assert!(snow_line > last, "{star:?}: {snow_line} AU after {last}");
            last = snow_line;
        }
        assert!((0.14..0.18).contains(&last), "{last} AU");
    }

    #[test]
    fn check_sun_bv() {
        let bv_sun = bv_color_index(5601.0);
        assert_eq!(0.6, bv_sun);
    }

    #[test]
    fn the_habitable_zone_is_finite_around_any_star() {
        let mut outer = 0.0;
        // Every class, from a rogue body to class O.
        for mass in [
            0.0005, 0.002, 0.006, 0.02, 0.1, 0.4, 0.8, 1.0, 1.3, 1.6, 1.8, 2.1, 5.0, 18.0, 60.0,
        ] {
            let star = PrimaryStar::new(mass);
            assert!(
                0.0 < star.ecosphere.0 && star.ecosphere.0 < star.ecosphere.1,
                "{:?}",
                star
            );
            assert!(
                star.ecosphere.1.is_finite() && star.ecosphere.1 > outer,
                "{:?}",
                star
            );
            outer = star.ecosphere.1;
            // In units of the distance where a planet gets Earth's sunlight.
            let relative = outer / star.stellar_luminosity.sqrt();
            assert!((1.4..2.3).contains(&relative), "{:?}", star);
        }
    }

    // #[test]
    // fn check_sun_color() {
    //     let color_sun = bv_to_rgb(0.6);
    //     assert_eq!("#fff3ea", color_sun);
    // }
}
