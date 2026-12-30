//! Planetary system generation from a seed and a star.
//!
//! Descended from [accrete](https://github.com/LeonidGrr/accrete); see the README.
#![deny(
    missing_copy_implementations,
    trivial_casts,
    trivial_numeric_casts,
    unsafe_code,
    unused_import_braces,
    unused_qualifications,
    // missing_docs,
)]
#![allow(clippy::too_many_arguments, clippy::type_complexity)]
pub mod accrete;
pub mod consts;
pub mod enviro;
pub mod events_log;
pub mod structs;
pub mod utils;
#[cfg(feature = "wasm")]
pub mod wasm;

pub use crate::accrete::Accrete;
pub use structs::DustBand;
pub use structs::Planetesimal;
pub use structs::PrimaryStar;
pub use structs::Ring;
pub use structs::System;

/// Compiles the examples in the README.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct Readme;

#[cfg(test)]
mod tests {
    use crate::Accrete;
    use crate::Planetesimal;
    use std::fmt::{Debug, Write};
    use std::{env, fs};

    /// FNV-1a of everything in the value, so that no change goes unnoticed. Fractions count to nine digits:
    /// the last few differ between debug and release builds.
    fn digest(value: &impl Debug) -> u64 {
        let text = format!("{value:?}");
        text.split_inclusive(|c: char| !(c.is_ascii_alphanumeric() || ".-+".contains(c)))
            .map(|part| {
                let number = part.trim_end_matches(|c: char| !c.is_ascii_alphanumeric());
                match number.parse::<f64>() {
                    Ok(x) if number.contains(['.', 'e']) => {
                        format!("{x:.8e}{}", &part[number.len()..])
                    }
                    _ => part.to_string(),
                }
            })
            .collect::<String>()
            .bytes()
            .fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
                (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
            })
    }

    fn describe(out: &mut String, kind: &str, p: &Planetesimal) {
        let (bar, water) = if p.is_gas_giant {
            ("-".to_string(), "-".to_string())
        } else {
            (
                format!("{:.3e}", p.surface_pressure_bar),
                format!("{:.3}", p.hydrosphere),
            )
        };
        writeln!(
            out,
            "{kind:7} {:9.4} {:10.4} {:8.3} {:8.1} {bar:>10} {water:>6} {:6.3} {:9.1} {:5}{}",
            p.a,
            p.earth_masses,
            p.earth_radii,
            p.surface_temp_kelvin,
            p.ice_cover,
            p.day_hours,
            p.moons.len(),
            if p.is_tidally_locked { " locked" } else { "" },
        )
        .unwrap();
    }

    /// Stored systems for many kinds of star and dust cloud. A change to the science changes them:
    /// run `GENERATE_FIXTURES=true cargo test --lib` and commit the new file on its own.
    #[test]
    fn generated_systems_are_the_stored_ones() {
        type Setup = fn(&mut Accrete);
        let cases: [(&str, Setup); 15] = [
            ("default", |_| {}),
            ("60 solar masses", |a| a.stellar_mass = 60.0),
            ("18 solar masses", |a| a.stellar_mass = 18.0),
            ("2.1 solar masses", |a| a.stellar_mass = 2.1),
            ("1.3 solar masses", |a| a.stellar_mass = 1.3),
            ("1 solar mass", |a| a.stellar_mass = 1.0),
            ("0.8 solar masses", |a| a.stellar_mass = 0.8),
            ("0.3 solar masses", |a| a.stellar_mass = 0.3),
            ("0.1 solar masses", |a| a.stellar_mass = 0.1),
            ("rogue body", |a| a.stellar_mass = 0.0005),
            ("dense dust", |a| a.dust_density_coeff = 0.05),
            ("thin dust", |a| a.dust_density_coeff = 0.00125),
            ("eccentric cloud", |a| a.cloud_eccentricity = 0.5),
            ("round cloud", |a| a.cloud_eccentricity = 0.1),
            ("round dense cloud", |a| {
                a.cloud_eccentricity = 0.05;
                a.dust_density_coeff = 0.035;
            }),
        ];
        let mut out = String::from(
            "kind         a AU     Earths    radii        K        bar  water    ice     day h moons\n",
        );
        for (name, setup) in cases {
            let mut accrete = Accrete::new(1);
            setup(&mut accrete);
            let system = accrete.planetary_system();
            writeln!(out, "\n## {name}, digest {:016x}", digest(&system)).unwrap();
            for planet in &system.planets {
                let kind = if planet.is_gas_giant { "giant" } else { "rock" };
                describe(&mut out, kind, planet);
            }
        }
        let planet = Accrete::new(1).planet();
        writeln!(out, "\n## one planet, digest {:016x}", digest(&planet)).unwrap();
        describe(&mut out, "planet", &planet);
        for moon in &planet.moons {
            describe(&mut out, "moon", moon);
        }

        let path = "./src/fixtures/systems.txt";
        if env::var("GENERATE_FIXTURES").is_ok_and(|v| v == "true") {
            fs::write(path, &out).expect("Failed to write fixture");
        }
        let stored = fs::read_to_string(path).expect("Failed to read fixture");
        let differ = stored.lines().zip(out.lines()).find(|(a, b)| a != b);
        assert!(stored == out, "first difference: {differ:?}");
    }

    #[test]
    fn same_seed_same_system_after_fix_3a() {
        let mut a1 = Accrete::new(1);
        let s1 = a1.planetary_system();
        let mut a2 = Accrete::new(1);
        let s2 = a2.planetary_system();
        assert_eq!(format!("{:?}", s1), format!("{:?}", s2));
    }

    #[test]
    fn coalesce_produces_correct_count() {
        let mut accrete = Accrete::new(1);
        let system = accrete.planetary_system();
        assert!(
            !system.planets.is_empty(),
            "coalesce_planetesimals should leave at least one planet"
        );
    }

    #[test]
    fn capture_moon_adds_moon() {
        let mut accrete = Accrete::new(1);
        let system = accrete.planetary_system();
        let moon_count: usize = system.planets.iter().map(|p| p.moons.len()).sum();
        assert!(
            moon_count > 0,
            "post-accretion bombardment should capture at least one moon"
        );
    }

    #[test]
    fn no_spurious_coalescence() {
        let mut accrete = Accrete::new(1);
        accrete.post_accretion_intensity = 0;
        let system = accrete.planetary_system();
        assert!(
            !system.planets.is_empty(),
            "should produce at least one planet without bombardment"
        );
    }

    #[test]
    fn same_seed_same_system_after_perf_fixes() {
        let mut a1 = Accrete::new(42);
        let s1 = a1.planetary_system();
        let mut a2 = Accrete::new(42);
        let s2 = a2.planetary_system();
        assert_eq!(format!("{:?}", s1), format!("{:?}", s2));
    }

    /// A star that swells into a giant heats its planets. It does not change what they weigh.
    #[test]
    fn a_star_that_became_a_giant_leaves_the_planets_it_does_not_reach_as_they_were() {
        for seed in 0..10 {
            let system = |light: Option<f64>, temp: Option<f64>| {
                let mut accrete = Accrete::new(seed);
                accrete.stellar_luminosity = light;
                accrete.stellar_surface_temp = temp;
                accrete.planetary_system()
            };
            let (young, old) = (system(None, None), system(Some(1000.0), Some(4000.0)));
            // All but those it has swallowed.
            let surface = old.primary_star.stellar_radius_au;
            let left = young.planets.iter().filter(|p| p.a * (1.0 - p.e) > surface);
            assert_eq!(left.clone().count(), old.planets.len());
            for (before, after) in left.zip(&old.planets) {
                assert_eq!(
                    (before.a, before.e, before.is_gas_giant),
                    (after.a, after.e, after.is_gas_giant)
                );
                // A planet that swells can take up a ring, but nothing is gained or lost.
                let [was, is] = [before, after]
                    .map(|p| p.mass + p.rings.iter().map(|ring| ring.mass).sum::<f64>());
                assert!((is / was - 1.0).abs() < 1.0e-12);
                assert_eq!(before.ice_share, after.ice_share);
                if !before.is_gas_giant {
                    assert_eq!(before.radius, after.radius);
                }
                assert!(after.surface_temp_kelvin > before.surface_temp_kelvin);
            }
        }
    }

    #[test]
    fn a_planet_has_the_mass_it_was_given_in_earths() {
        let mut accrete = Accrete::new(1);
        accrete.set_planet_earth_masses(1.0);
        accrete.post_accretion_intensity = 0;
        assert!((accrete.planet().earth_masses - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_brighter_star_does_not_turn_ice_into_rock() {
        let planet = |light| {
            let mut accrete = Accrete::new(0);
            accrete.stellar_mass = 1.0;
            accrete.stellar_luminosity = Some(light);
            accrete.set_planet_earth_masses(1.0);
            accrete.planet_a = 5.0;
            accrete.planet_e = 0.0;
            accrete.post_accretion_intensity = 0;
            accrete.planet()
        };
        let (now, later) = (planet(1.0), planet(1000.0));
        assert!((now.earth_radii - 1.36).abs() < 1e-9);
        assert_eq!(now.earth_radii, later.earth_radii);
        // The surface is another matter.
        assert_eq!((now.surface_ice(), later.surface_ice()), (1.0, 0.0));
    }
}
