use crate::{
    consts::{DAYS_IN_A_YEAR, KM_PER_AU},
    enviro::period,
    structs::Planetesimal,
    utils::random_id,
};

use rand::RngCore;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Ring {
    /// Distance of the middle of the ring from the center of the planet in AU.
    pub a: f64,
    /// In solar masses.
    pub mass: f64,
    /// In km, from the inner to the outer edge.
    pub width: f64,
    pub id: String,
}

/// Nearest a ring comes to its planet, in radii of the planet: the inner edge of Saturn's D ring. A rule of thumb.
/// Below it the ring runs into the planet's air.
pub(crate) const INNERMOST: f64 = 1.11;

/// What is left after `years` of a ring that began with `share` of its planet's mass, and how far in from the Roche
/// limit it has spread, as a share of that distance. `orbit` is the time in years to go round once there.
///
/// Crida and Charnoz (2012), Science 338, 1196, supplement, equations S6 and S7: a ring held together by its own
/// gravity is sticky in proportion to the square of its mass, and lasts `0.0425 / share^2` orbits. So heavy rings empty fast
/// and all end up alike. The width grows with the fourth root of time: Salmon et al. (2010), Icarus 209, 771.
/// They also find that a ring too thin for its own gravity to matter nearly stops spreading. That is
/// left out, so the oldest rings may be too light here.
fn spread(share: f64, orbit: f64, years: f64) -> (f64, f64) {
    let lifetimes = years / orbit * share.powi(2) / 0.0425;
    (
        share / (1.0 + 2.0 * lifetimes).sqrt(),
        lifetimes.powf(0.25).min(1.0),
    )
}

/// Makes one ring of all a planet has, and lets it spread for the age of the star.
///
/// What leaves the ring is added to the planet, which keeps the books straight and is not what is measured. In truth most of it moves out past the Roche limit, where it gathers
/// into small moons, as Saturn's may have: same papers. How much depends on where the ring began. These are left out. So are rings made later,
/// ice that evaporates near the star, and fine dust that sunlight and air drag down.
pub(crate) fn spread_rings(planet: &mut Planetesimal, years: f64) {
    let rings = std::mem::take(&mut planet.rings);
    let mass: f64 = rings.iter().map(|ring| ring.mass).sum();
    if mass <= 0.0 {
        return;
    }
    let limit = rings.iter().map(|ring| ring.a * ring.mass).sum::<f64>() / mass;
    let orbit = period(&limit, &mass, &planet.mass) / DAYS_IN_A_YEAR;
    let (share, reach) = spread(mass / planet.mass, orbit, years);
    let Some(mut ring) = rings.into_iter().max_by(|a, b| a.mass.total_cmp(&b.mass)) else {
        return;
    };
    ring.mass = share * planet.mass;
    planet.mass += mass - ring.mass;
    ring.width = ring.width.max(reach * limit * KM_PER_AU);
    ring.a = limit - ring.width / 2.0 / KM_PER_AU;
    planet.rings = vec![ring];
}

impl Ring {
    /// Nearest and farthest edge, in AU from the center of the planet.
    pub fn edges(&self) -> (f64, f64) {
        let half = self.width / 2.0 / KM_PER_AU;
        (self.a - half, self.a + half)
    }

    /// Makes the ring end at `INNERMOST` of these radii from the planet. False if none of it is farther out.
    ///
    /// A ring that is cut off keeps its mass, now packed closer. The formula for the mass counts what fell on the planet
    /// already, and it does not say where in the ring the rest is.
    pub(crate) fn clear_of(&mut self, planet_radius_km: f64) -> bool {
        let floor = INNERMOST * planet_radius_km / KM_PER_AU;
        let (inner, outer) = self.edges();
        if inner < floor && outer > floor {
            self.a = (floor + outer) / 2.0;
            self.width = (outer - floor) * KM_PER_AU;
        }
        outer > floor
    }

    /// A moon that has just broken up. That it is two of its radii wide is a rule of thumb.
    pub fn from_planet(roche_limit: f64, moon: &Planetesimal) -> Self {
        Ring {
            a: roche_limit,
            mass: moon.mass,
            width: moon.radius * 2.0,
            id: moon.id.clone(),
        }
    }

    pub fn new(a: f64, mass: f64, width: f64, rng: &mut dyn RngCore) -> Self {
        Ring {
            a,
            mass,
            width,
            id: random_id(rng),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Saturn's go round once in 14 hours near the Roche limit and have 2.7e-8 of its mass: Iess et al. (2019),
    /// Science 364, eaat2965.
    #[test]
    fn heavy_rings_all_end_up_about_as_heavy_as_saturns() {
        let orbit = 14.0 / 24.0 / DAYS_IN_A_YEAR;
        let left = |share: f64, years: f64| spread(share, orbit, years).0;
        for share in [1.0e-6, 1.0e-4, 1.0e-2] {
            let old = left(share, 4.6e9);
            assert!((2.7e-8..2.0e-7).contains(&old), "{share} {old}");
            assert!(left(share, 1.0e8) > 5.0 * old);
            assert_eq!(spread(share, orbit, 4.6e9).1, 1.0);
        }
    }

    #[test]
    fn a_light_ring_stays_and_a_new_one_has_not_spread() {
        assert_eq!(spread(1.0e-3, 1.0e-3, 0.0), (1.0e-3, 0.0));
        let (left, reach) = spread(1.0e-10, 1.0e-3, 4.6e9);
        assert!(
            left > 0.999e-10 && (0.01..0.1).contains(&reach),
            "{left} {reach}"
        );
    }

    #[test]
    fn a_ring_ends_above_the_planet() {
        let ring = |inner: f64, outer: f64| Ring {
            a: (inner + outer) / 2.0 / KM_PER_AU,
            mass: 1.0,
            width: outer - inner,
            id: String::new(),
        };
        let mut wide = ring(100.0, 200.0);
        assert!(wide.clear_of(100.0));
        assert_eq!(wide.mass, 1.0);
        let (inner, outer) = wide.edges();
        assert!((inner * KM_PER_AU - 111.0).abs() < 1.0e-6);
        assert!((outer * KM_PER_AU - 200.0).abs() < 1.0e-6);
        let same = wide.clone();
        assert!(wide.clear_of(99.0) && wide == same);
        assert!(!ring(90.0, 110.0).clear_of(100.0));
    }
}
