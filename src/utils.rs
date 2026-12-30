use crate::consts::*;
use rand::{Rng, RngCore, distributions::Alphanumeric};

pub fn random_id(rng: &mut dyn RngCore) -> String {
    rng.sample_iter(&Alphanumeric)
        .take(7)
        .map(char::from)
        .collect()
}

pub fn about(value: f64, variation: f64, rng: &mut dyn RngCore) -> f64 {
    rng.gen_range(value - variation..value + variation)
}

pub fn reduced_mass(mass: &f64) -> f64 {
    (mass / (1.0 + mass)).powf(1.0 / 4.0)
}

pub fn inner_effect_limit(a: &f64, e: &f64, mass: &f64) -> f64 {
    let mass = reduced_mass(mass);
    perihelion_distance(a, e) * (1.0 - mass)
}

pub fn outer_effect_limit(a: &f64, e: &f64, mass: &f64) -> f64 {
    let mass = reduced_mass(mass);
    aphelion_distance(a, e) * (1.0 + mass)
}

pub fn inner_swept_limit(a: &f64, e: &f64, mass: &f64, cloud_eccentricity: &f64) -> f64 {
    inner_effect_limit(a, e, mass) / (1.0 + cloud_eccentricity)
}

pub fn outer_swept_limit(a: &f64, e: &f64, mass: &f64, cloud_eccentricity: &f64) -> f64 {
    outer_effect_limit(a, e, mass) / (1.0 - cloud_eccentricity)
}

/// The distance between the orbiting body and the sun at it's closest approach.
pub fn perihelion_distance(radius: &f64, eccentricity: &f64) -> f64 {
    radius * (1.0 - eccentricity)
}

// The distance between the orbiting body and the sun at it's furthest approach.
pub fn aphelion_distance(radius: &f64, eccentricity: &f64) -> f64 {
    radius * (1.0 + eccentricity)
}

pub fn random_eccentricity(rng: &mut dyn RngCore) -> f64 {
    let random: f64 = rng.gen_range(0.0..1.0);
    1.0 - (1.0 - random).powf(ECCENTRICITY_COEFF)
}

/// Roche limit for planet / moon system in AU. Moon radius passes in AU, masses in solar mass.
pub fn roche_limit_au(planet_mass: &f64, moon_mass: &f64, moon_radius: &f64) -> f64 {
    moon_radius / KM_PER_AU * (2.0 * (planet_mass / moon_mass)).powf(1.0 / 3.0)
}

/// Distance from the planet in AU at which its tides pull apart a moon that only its own gravity holds
/// together. Masses in solar masses, the moon's radius in km.
///
/// Roche (1849): 2.44 planet radii times the cube root of the planet's density over the moon's. In the moon's
/// radius and the two masses it is the same, whatever the size of the planet. `roche_limit_au` is for a
/// moon that keeps its shape, about half as far out.
pub fn fluid_roche_limit_au(planet_mass: &f64, moon_mass: &f64, moon_radius: &f64) -> f64 {
    2.44 * moon_radius / KM_PER_AU * (planet_mass / moon_mass).cbrt()
}

/// Hill sphere radius for planet / moon system in AU.
pub fn hill_sphere_au(
    planet_axis: &f64,
    planet_eccn: &f64,
    planet_mass: &f64,
    stellar_mass: &f64,
) -> f64 {
    planet_axis * (1.0 - planet_eccn) * (planet_mass / (3.0 * stellar_mass)).powf(1.0 / 3.0)
}

/// Clearing neightbourhood around planets orbit Margot's П discriminant (masses in solar mass, axis untiless)
/// <https://en.wikipedia.org/wiki/Clearing_the_neighbourhood>
pub fn clearing_neightbourhood(planet_mass: &f64, planet_axis: &f64, stellar_mass: &f64) -> f64 {
    let planet_mass_earth_mass = planet_mass * EARTH_MASSES_PER_SOLAR_MASS;
    // Coeff depends on extent of clearing required and parents star lifetime (~10 billion years for main-seq)
    let k = 807.0;
    (planet_mass_earth_mass / (stellar_mass.powf(5.0 / 2.0) * planet_axis.powf(9.0 / 8.0))) * k
}

/// Orbital radius is in AU, eccentricity is unitless, and the stellar luminosity ratio is with respect to the sun.
/// The value returned is the mass at which the planet begins to accrete gas as well as dust, and is in units of solar masses.
pub fn critical_limit(
    b: &f64,
    orbital_radius: &f64,
    eccentricity: &f64,
    stellar_luminosity_ratio: &f64,
) -> f64 {
    let perihelion_dist = orbital_radius - orbital_radius * eccentricity;
    let temp = perihelion_dist * stellar_luminosity_ratio.sqrt();
    b * temp.powf(-0.75)
}

/// Semi-minor axis of an orbit, in the units of `a`.
pub fn semi_minor_axis(a: f64, e: f64) -> f64 {
    a * (1.0 - e.powf(2.0)).sqrt()
}

/// Interpolates `(x, y)` pairs in the logarithm of `x`. Outside them the nearest pair's slope goes on.
pub fn interpolate(points: impl Iterator<Item = (f64, f64)> + Clone, x: f64) -> f64 {
    let mut pairs = points.clone().zip(points.skip(1)).peekable();
    let ((x0, y0), (x1, y1)) = loop {
        let pair = pairs.next().expect("at least two points");
        if x <= pair.1.0 || pairs.peek().is_none() {
            break pair;
        }
    };
    y0 + (y1 - y0) * (x / x0).ln() / (x1 / x0).ln()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn check_earth_moon_roche_limit() {
        let earth_mass = 2.988000001494E-6;
        let moon_mass = earth_mass * 0.012;
        let moon_radius = 1737.5;
        let earth_moon_roche_limit =
            roche_limit_au(&earth_mass, &moon_mass, &moon_radius) * KM_PER_AU;
        assert!(earth_moon_roche_limit > 9400.0 && earth_moon_roche_limit < 9600.0);
    }

    /// 2.44 radii of the planet for a moon of the same density, and the cube root of the ratio for others.
    #[test]
    fn the_fluid_limit_is_roches() {
        let mass = |density: f64, radius: f64| density * radius.powi(3);
        for (planet, moon) in [(1.0, 1.0), (0.7, 3.5), (5.5, 0.9)] {
            let limit = fluid_roche_limit_au(&mass(planet, 60_000.0), &mass(moon, 300.0), &300.0);
            let radii = limit * KM_PER_AU / 60_000.0;
            let expected = 2.44 * (planet / moon).powf(1.0 / 3.0);
            assert!(
                (radii / expected - 1.0).abs() < 1.0e-12,
                "{radii} {expected}"
            );
        }
    }

    /// A check of scale only. Saturn's bright rings end 136,775 km from its center, but moons hold that edge in
    /// place (Tajeddine et al. 2017, ApJS 232, 28), not the limit for a moon of ice.
    #[test]
    fn the_fluid_limit_is_about_as_wide_as_saturns_rings() {
        let saturn = 95.16 / EARTH_MASSES_PER_SOLAR_MASS;
        let grams = 0.93 * 4.0 / 3.0 * PI * (200.0 * CM_PER_KM).powi(3);
        let moon = grams / SOLAR_MASS_IN_GRAMS;
        let limit = fluid_roche_limit_au(&saturn, &moon, &200.0) * KM_PER_AU;
        assert!((limit / 136_775.0 - 1.0).abs() < 0.07, "{limit} km");
    }
}
