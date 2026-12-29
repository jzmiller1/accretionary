use crate::consts::*;
use crate::structs::main_sequence;

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct PrimaryStar {
    pub stellar_mass: f64,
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
    pub ecosphere: (f64, f64),
}

impl PrimaryStar {
    /// A main-sequence star, or a brown dwarf, of this mass in solar masses.
    pub fn new(stellar_mass: f64) -> Self {
        Self::observed(stellar_mass, None, None, None)
    }

    /// A star whose light (solar units), surface temperature (K) or age (years) may be known. What
    /// is not known is that of a main-sequence star of the same mass. Give at least the light and
    /// temperature for giants and other evolved stars.
    ///
    /// An unknown age is the star's hydrogen-burning life, but at most `MAX_SYSTEM_AGE`.
    pub fn observed(
        stellar_mass: f64,
        luminosity: Option<f64>,
        surface_temp: Option<f64>,
        age: Option<f64>,
    ) -> Self {
        let typical = main_sequence::luminosity(stellar_mass, age.unwrap_or(MAX_SYSTEM_AGE));
        let stellar_luminosity = luminosity.unwrap_or(typical);
        let main_seq_age = main_sequence_age(stellar_mass, typical);
        let age = age.unwrap_or(main_seq_age.min(MAX_SYSTEM_AGE));
        let (stellar_radius_au, stellar_surface_temp) = match surface_temp {
            Some(temp) => (radius_from_light(stellar_luminosity, temp), temp),
            None => {
                let radius = main_sequence::radius_au(stellar_mass);
                (radius, stellar_surface_temp(radius, stellar_luminosity))
            }
        };
        let spectral_class = spectral_class(&stellar_surface_temp);
        let bv_color_index = bv_color_index(stellar_surface_temp);
        let color = bv_to_rgb(bv_color_index);
        let ecosphere = ecosphere(&stellar_luminosity, &spectral_class);

        Self {
            stellar_mass,
            stellar_luminosity,
            main_seq_age,
            age,
            ecosphere,
            stellar_surface_temp,
            stellar_radius_au,
            spectral_class,
            bv_color_index,
            color,
        }
    }
}

/// Star min-max habitable zone
/// [Normalized solar flux factor](http://www.solstation.com/habitable.html)
/// [Red dwarfs habitable zone 1](https://en.wikipedia.org/wiki/Habitability_of_red_dwarf_systems)
/// [Planetary_habitability](https://en.wikipedia.org/wiki/Planetary_habitability)
pub fn ecosphere(luminosity: &f64, spectral_class: &SpectralClass) -> (f64, f64) {
    let (outer_normalized_flux_factor, inner_normalized_flux_factor) = match spectral_class {
        // Brown dwarfs, approximated. Colder bodies take the values of class T.
        SpectralClass::Rogue | SpectralClass::Y | SpectralClass::T => (0.05, 0.2),
        SpectralClass::L => (0.16, 0.7),
        // Main seq sun-like classes
        SpectralClass::M => (0.27, 1.05),
        SpectralClass::K => (0.27, 1.05),
        // Original values
        // SpectralClass::G => (0.48, 1.51),
        SpectralClass::G => (0.36, 1.41),
        // Values for an F0 star of 7200 K, the hottest one Kasting, Whitmire and Reynolds (1993, Icarus 101, 108) modelled. Hotter stars take the same values.
        SpectralClass::F | SpectralClass::A | SpectralClass::B | SpectralClass::O => (0.46, 1.9),
    };
    let min_ecosphere_radius = (luminosity / inner_normalized_flux_factor).sqrt();
    let max_ecosphere_radius = (luminosity / outer_normalized_flux_factor).sqrt();
    (min_ecosphere_radius, max_ecosphere_radius)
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
            assert!((1.4..4.5).contains(&relative), "{:?}", star);
        }
    }

    // #[test]
    // fn check_sun_color() {
    //     let color_sun = bv_to_rgb(0.6);
    //     assert_eq!("#fff3ea", color_sun);
    // }
}
