use crate::consts::KM_PER_AU;
use crate::enviro::*;
use crate::events_log::accrete_event::AccreteEvents;
use crate::events_log::event_source::EventSource;
use crate::structs::*;
use crate::utils::*;

use rand::distributions::WeightedIndex;
use rand::prelude::*;
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct System {
    pub primary_star: PrimaryStar,
    /// None that the star has swallowed, so there can be none at all.
    pub planets: Vec<Planetesimal>,
    pub cloud_eccentricity: f64,
    pub dust_density_coeff: f64,
    pub k: f64,
    pub b: f64,
    pub planetesimal_inner_bound: f64,
    pub planetesimal_outer_bound: f64,
    pub inner_dust: f64,
    pub outer_dust: f64,
    pub dust_bands: Vec<DustBand>,
    pub dust_left: bool,
}

impl System {
    pub fn set_initial_conditions(
        primary_star: PrimaryStar,
        dust_density_coeff: f64,
        k: f64,
        cloud_eccentricity: f64,
        b: f64,
    ) -> Self {
        let stellar_mass = primary_star.initial_mass;
        let planetesimal_inner_bound = innermost_planet(&stellar_mass);
        let planetesimal_outer_bound = outermost_planet(&stellar_mass);
        let inner_dust = 0.0;
        let outer_dust = stellar_dust_limit(&stellar_mass);
        let dust_band = DustBand::new(outer_dust, inner_dust, true, true);
        let dust_bands = vec![dust_band];

        Self {
            primary_star,
            planets: Vec::new(),
            k,
            b,
            dust_density_coeff,
            cloud_eccentricity,
            planetesimal_inner_bound,
            planetesimal_outer_bound,
            inner_dust,
            outer_dust,
            dust_bands,
            dust_left: true,
        }
    }

    pub fn distribute_planetary_masses(
        &mut self,
        rng: &mut dyn RngCore,
        mut events_log: Option<&mut AccreteEvents>,
    ) {
        let Self {
            primary_star,
            planets,
            k,
            b,
            dust_density_coeff,
            cloud_eccentricity,
            planetesimal_inner_bound,
            planetesimal_outer_bound,
            dust_bands,
            dust_left,
            ..
        } = self;
        let stellar_mass = &primary_star.initial_mass;
        let stellar_luminosity = &primary_star.formation_luminosity();

        while *dust_left {
            let mut p = Planetesimal::new(planetesimal_inner_bound, planetesimal_outer_bound, rng);
            p.event("planetesimal_created", events_log.as_deref_mut());

            let inside_range = inner_swept_limit(&p.a, &p.e, &p.mass, cloud_eccentricity);
            let outside_range = outer_swept_limit(&p.a, &p.e, &p.mass, cloud_eccentricity);
            let dust_density = dust_density(dust_density_coeff, stellar_mass, &p.a);
            let crit_mass = critical_limit(b, &p.a, &p.e, stellar_luminosity);

            if dust_availible(dust_bands, &inside_range, &outside_range) {
                accrete_dust(
                    &mut p.mass,
                    &p.a,
                    &p.e,
                    &crit_mass,
                    dust_bands,
                    cloud_eccentricity,
                    &dust_density,
                    k,
                );

                let min = inner_swept_limit(&p.a, &p.e, &p.mass, cloud_eccentricity);
                let max = outer_swept_limit(&p.a, &p.e, &p.mass, cloud_eccentricity);

                update_dust_lanes(dust_bands, min, max, &p.mass, &crit_mass);
                compress_dust_lanes(dust_bands);

                dust_bands.event("dust_bands_updated", events_log.as_deref_mut());

                if p.mass > crit_mass {
                    p.is_gas_giant = true;
                    p.event("planetesimal_to_gas_giant", events_log.as_deref_mut());
                }

                p.orbit_clearing = clearing_neightbourhood(&p.mass, &p.a, stellar_mass);
                if p.orbit_clearing < 1.0 {
                    p.is_dwarf_planet = true;
                }
                p.take_up_ice(stellar_luminosity);
                p.radius = size::radius_km(
                    p.mass,
                    p.is_gas_giant,
                    p.ice_share,
                    p.a,
                    *stellar_luminosity,
                );

                p.event("planetesimal_updated", events_log.as_deref_mut());

                planets.push(p);
                planets.sort_by(|p1, p2| p1.a.partial_cmp(&p2.a).unwrap());
                coalesce_planetesimals(
                    stellar_luminosity,
                    stellar_mass,
                    planets,
                    rng,
                    events_log.as_deref_mut(),
                );
            }

            *dust_left = dust_availible(
                dust_bands,
                planetesimal_inner_bound,
                planetesimal_outer_bound,
            );
        }
    }

    pub fn post_accretion(
        &mut self,
        intensity: u32,
        rng: &mut dyn RngCore,
        mut events_log: Option<&mut AccreteEvents>,
    ) {
        self.event("post_accretion_started", events_log.as_deref_mut());

        let Self {
            primary_star,
            planets,
            ..
        } = self;

        let mut weights = Vec::new();
        for p in planets.iter_mut() {
            weights.push(p.mass * p.a);
        }

        let dist = WeightedIndex::new(&weights).unwrap();
        for _i in 0..intensity {
            let p = &mut planets[dist.sample(rng)];
            let Planetesimal { a, e, mass, .. } = p;
            let r_inner = inner_effect_limit(a, e, mass);
            let r_outer = outer_effect_limit(a, e, mass);
            let formation_luminosity = &primary_star.formation_luminosity();
            let mut outer_body =
                Planetesimal::random_outer_body(&r_inner, &r_outer, formation_luminosity, rng);

            outer_body.event("outer_body_injected", events_log.as_deref_mut());

            planetesimals_intersect(
                &mut outer_body,
                p,
                formation_luminosity,
                &primary_star.initial_mass,
                rng,
                events_log.as_deref_mut(),
            );
        }
    }

    /// Lets the time since the planets formed pass, from their formation to the age of the star: rings spread, and
    /// orbits widen for the mass it has lost. Rings go first, because what falls from them adds to the planet's mass.
    ///
    /// For once, between `post_accretion` and `process_planets`. A second time ages them again.
    pub fn grow_old(&mut self) {
        for planet in &mut self.planets {
            spread_rings(planet, self.primary_star.age);
            planet.widen_orbit(&self.primary_star);
        }
    }

    /// Works out the environment of every planet in the light the star has now. It can be done again, and
    /// then moves no orbit or ring: `grow_old` does that. Those it has swallowed are taken away, with their moons and rings.
    ///
    /// Swallowed are those whose orbit now reaches the surface the star has now. More planets can be lost, to the
    /// star's tides or to a larger size it had before: Villaver et al. (2014), ApJ 794, 3. A star that shrank
    /// again, such as a white dwarf, therefore keeps planets here that it would have swallowed.
    pub fn process_planets(&mut self, rng: &mut dyn RngCore) {
        let star = &self.primary_star;
        let seed = rng.next_u64();
        self.planets
            .retain(|planet| perihelion_distance(&planet.a, &planet.e) > star.stellar_radius_au);
        for planet in self.planets.iter_mut() {
            finish_planet(planet, star, seed);
        }
    }
}

/// Check planetesimal coalescence. Iterates `planets` in place; removes a
/// body from the Vec only on actual coalescence. The previous implementation
/// allocated a shadow Vec and cloned every planet on every call regardless
/// of whether any coalescence occurred — costly on the post-accretion hot
/// path where most calls have no intersections.
pub fn coalesce_planetesimals(
    primary_star_luminosity: &f64,
    primary_star_mass: &f64,
    planets: &mut Vec<Planetesimal>,
    rng: &mut dyn RngCore,
    mut events_log: Option<&mut AccreteEvents>,
) {
    let mut i = 1;
    while i < planets.len() {
        let do_intersect = {
            let p = &planets[i];
            let prev_p = &planets[i - 1];
            check_orbits_intersect(p.a, p.e, p.mass, prev_p.a, prev_p.e, prev_p.mass)
        };
        if do_intersect {
            // Remove planets[i] by value, merge it into planets[i-1] in place.
            let mut p = planets.remove(i);
            planetesimals_intersect(
                &mut p,
                &mut planets[i - 1],
                primary_star_luminosity,
                primary_star_mass,
                rng,
                events_log.as_deref_mut(),
            );
            // Do not advance i — the merged body may now intersect planets[i].
        } else {
            i += 1;
        }
    }
}

/// Two planetesimals intersect
pub fn planetesimals_intersect(
    p: &mut Planetesimal,
    prev_p: &mut Planetesimal,
    primary_star_luminosity: &f64,
    primary_star_mass: &f64,
    rng: &mut dyn RngCore,
    mut events_log: Option<&mut AccreteEvents>,
) {
    // Moon is not likely to capture other moon in a presence of planet
    if p.is_moon {
        *prev_p = coalesce_two_planets(
            prev_p,
            p,
            primary_star_luminosity,
            events_log.as_deref_mut(),
        );
    } else {
        // Compute roche_limit from scalars — avoids deep-cloning both bodies
        // (each carries Vec<Planetesimal> moons + Vec<Ring> rings) just to read
        // three f64s. The original code cloned `larger` and `smaller` purely to
        // satisfy the borrow checker. Third arg to roche_limit_au is the
        // smaller/moon body's radius (see roche_limit_au doc in utils.rs).
        let (larger_mass, smaller_mass, smaller_radius) = if p.mass >= prev_p.mass {
            (p.mass, prev_p.mass, prev_p.radius)
        } else {
            (prev_p.mass, p.mass, p.radius)
        };
        let roche_limit = roche_limit_au(&larger_mass, &smaller_mass, &smaller_radius);
        // Planetesimals collide or one capture another as moon
        if (prev_p.a - p.a).abs() <= roche_limit * 2.0 {
            *prev_p = coalesce_two_planets(
                prev_p,
                p,
                primary_star_luminosity,
                events_log.as_deref_mut(),
            );
        } else {
            // Ensure prev_p holds the larger body before capture_moon. Use
            // `>=` to preserve the original tiebreak (p wins on equal mass).
            if p.mass >= prev_p.mass {
                std::mem::swap(p, prev_p);
            }
            // Take owned values out of the &mut slots via placeholder. The
            // placeholder left in *p is dropped at scope end (the slot is
            // either a Vec::remove local or a fresh outer_body local);
            // *prev_p is overwritten by the capture_moon result below.
            let prev_owned = std::mem::replace(prev_p, Planetesimal::placeholder());
            let p_owned = std::mem::replace(p, Planetesimal::placeholder());
            *prev_p = capture_moon(
                prev_owned,
                p_owned,
                primary_star_mass,
                rng,
                events_log.as_deref_mut(),
            );
            prev_p
                .moons
                .sort_by(|p1, p2| p1.a.partial_cmp(&p2.a).unwrap());
            coalesce_planetesimals(
                primary_star_luminosity,
                primary_star_mass,
                &mut prev_p.moons,
                rng,
                events_log.as_deref_mut(),
            );
            moons_to_rings(prev_p, events_log);
        }
    }
}

/// Check if planetesimals have an overlapping orbits
fn check_orbits_intersect(
    p1_a: f64,
    p1_e: f64,
    p1_mass: f64,
    p2_a: f64,
    p2_e: f64,
    p2_mass: f64,
) -> bool {
    let diff = p2_a - p1_a;
    let (dist1, dist2) = match diff > 0.0 {
        true => {
            let dist1 = outer_effect_limit(&p1_a, &p1_e, &p1_mass) - p1_a;
            let dist2 = p2_a - inner_effect_limit(&p2_a, &p2_e, &p2_mass);
            (dist1, dist2)
        }
        false => {
            let dist1 = p1_a - inner_effect_limit(&p1_a, &p1_e, &p1_mass);
            let dist2 = outer_effect_limit(&p2_a, &p2_e, &p2_mass) - p2_a;
            (dist1, dist2)
        }
    };
    diff.abs() < dist1.abs() || diff.abs() < dist2.abs()
}

/// Two planetesimals collide and form one planet, of what both were made of.
fn coalesce_two_planets(
    a: &Planetesimal,
    b: &Planetesimal,
    stellar_luminosity: &f64,
    events_log: Option<&mut AccreteEvents>,
) -> Planetesimal {
    let new_mass = a.mass + b.mass;
    let new_axis = new_mass / (a.mass / a.a + b.mass / b.a);
    let term1 = a.mass * (a.a * (1.0 - a.e.powf(2.0))).sqrt();
    let term2 = b.mass * (b.a * (1.0 - b.e.powf(2.0))).sqrt();
    let term3 = (term1 + term2) / (new_mass * new_axis.sqrt());
    let term4 = 1.0 - term3.powf(2.0);
    let new_eccn = term4.abs().sqrt();
    let mut coalesced = a.clone();

    coalesced.mass = new_mass;
    coalesced.a = new_axis;
    coalesced.e = new_eccn;
    coalesced.b = semi_minor_axis(new_axis, new_eccn);
    coalesced.is_gas_giant = a.is_gas_giant || b.is_gas_giant;
    if !coalesced.is_moon {
        coalesced.distance_to_primary_star = new_axis;
        for moon in &mut coalesced.moons {
            moon.distance_to_primary_star = new_axis;
        }
    }
    let average = |of: fn(&Planetesimal) -> f64| (a.mass * of(a) + b.mass * of(b)) / new_mass;
    coalesced.ice_share = average(|body| body.ice_share);
    coalesced.nitrogen_share = average(|body| body.nitrogen_share);
    coalesced.radius = size::radius_km(
        coalesced.mass,
        coalesced.is_gas_giant,
        coalesced.ice_share,
        // A moon's own `a` is its distance from the planet.
        coalesced.distance_to_primary_star,
        *stellar_luminosity,
    );
    coalesced.has_collision = true;

    let event_type = match a.is_moon && b.is_moon {
        true => format!("moons_coalesced:{}:{}", a.id, b.id),
        false => format!("planetesimals_coalesced:{}:{}", a.id, b.id),
    };

    coalesced.event(event_type.as_str(), events_log);

    coalesced
}

/// The widest orbit, in AU, on which a moon of this eccentricity stays with the planet.
///
/// Rosario-Franco et al. (2020), AJ 159, 260, table 1: moons that lasted 100,000 orbits of the planet from
/// every place they were started, in the plane of its orbit and going round the same way. The older limit of
/// Domingos et al. (2006), 0.49 of the Hill radius, lets most moons near it escape, depending on where
/// they start. Moons going the other way are stable farther out, which is not used.
fn outermost_moon(planet: &Planetesimal, stellar_mass: &f64, moon_e: f64) -> f64 {
    let hill_radius = planet.a * (planet.mass / (3.0 * stellar_mass)).cbrt();
    0.4031 * (1.0 - 1.1230 * planet.e - 0.1862 * moon_e).max(0.0) * hill_radius
}

/// Works out the environment of a planet and its moons, now that its orbit is final. Moons that are too
/// far out to stay are let go, and rings that reach down to the planet fall on it.
///
/// Each body draws from random numbers of its own, which follow from the seed and its id. So a body
/// more or less, or another order, changes no other body.
pub(crate) fn finish_planet(planet: &mut Planetesimal, star: &PrimaryStar, seed: u64) {
    // FNV-1a.
    let own_rng = |id: &str| {
        let start = 0xcbf2_9ce4_8422_2325 ^ seed;
        ChaCha8Rng::seed_from_u64(id.bytes().fold(start, |hash, byte| {
            (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
        }))
    };

    let moons = std::mem::take(&mut planet.moons);
    planet.derive_planetary_environment(star, &star.stellar_mass, &mut own_rng(&planet.id));
    // The planet may have grown since a ring formed, or swollen in brighter light. What falls on it makes it
    // heavier, which can bring down the next ring. What the ring was made of is not known, so the planet's
    // share of ice stays.
    loop {
        let radius = planet.radius;
        let (left, fallen): (Vec<_>, Vec<_>) = std::mem::take(&mut planet.rings)
            .into_iter()
            .partition(|ring| ring.clone().clear_of(radius));
        planet.rings = left;
        if fallen.is_empty() {
            break;
        }
        planet.mass += fallen.iter().map(|ring| ring.mass).sum::<f64>();
        planet.derive_planetary_environment(star, &star.stellar_mass, &mut own_rng(&planet.id));
    }
    let radius = planet.radius;
    planet.rings.retain_mut(|ring| ring.clear_of(radius));
    // Bodies that merged since it formed changed its mass and orbit too.
    planet.orbit_clearing = clearing_neightbourhood(&planet.mass, &planet.a, &star.stellar_mass);
    planet.is_dwarf_planet = planet.orbit_clearing < 1.0;
    for mut moon in moons {
        let mut moon_rng = own_rng(&moon.id);
        if moon.a <= outermost_moon(planet, &star.stellar_mass, moon.e) {
            moon.derive_planetary_environment(star, &planet.mass, &mut moon_rng);
            planet.moons.push(moon);
        }
    }
}

/// Larger planetsimal capture smaller as moon. Takes ownership of both
/// bodies and modifies the larger (`planet`) in place — only the smaller
/// body's id String is cloned (for the event message), not the struct.
fn capture_moon(
    mut planet: Planetesimal,
    mut moon: Planetesimal,
    stellar_mass: &f64,
    rng: &mut dyn RngCore,
    events_log: Option<&mut AccreteEvents>,
) -> Planetesimal {
    moon.is_moon = true;
    let moon_id = moon.id.clone();

    // Recalcualte planetary axis
    let new_mass = planet.mass + moon.mass;
    let new_axis = new_mass / (planet.mass / planet.a + moon.mass / moon.a);
    let term1 = planet.mass * (planet.a * (1.0 - planet.e.powf(2.0))).sqrt();
    let term2 = moon.mass * (moon.a * (1.0 - moon.e.powf(2.0))).sqrt();
    let term3 = (term1 + term2) / (new_mass * new_axis.sqrt());
    let term4 = 1.0 - term3.powf(2.0);
    let new_eccn = term4.abs().sqrt();
    planet.a = new_axis;
    planet.e = new_eccn;
    planet.b = semi_minor_axis(planet.a, planet.e);
    planet.distance_to_primary_star = new_axis;
    planet.hill_sphere = hill_sphere_au(&planet.a, &planet.e, &planet.mass, stellar_mass);

    // Add moon to planetary moons, recalculate disturbed orbits of moons
    planet.moons.append(&mut moon.moons);
    planet.moons.push(moon);

    let mut moons = std::mem::take(&mut planet.moons);
    for m in moons.iter_mut() {
        m.e = random_eccentricity(rng);
        m.a = rng.gen_range(0.0..1.0) * outermost_moon(&planet, stellar_mass, m.e);
        m.b = m.a * (1.0 - m.e.powf(2.0)).sqrt();
        m.distance_to_primary_star = planet.a;
    }
    planet.moons = moons;

    planet.event(
        format!("planetesimal_capture_moon:{}:{}", planet.id, moon_id).as_str(),
        events_log,
    );

    planet
}

/// Moons whose orbit takes them to where the planet's tides pull them apart become rings there.
///
/// This crate's own choices: a moon breaks up as a fluid would, all at once, as soon as its closest approach
/// is within the limit. All of it goes into a ring at the limit, even if it would have hit the planet. Loose
/// rubble lasts nearer in than a fluid, and one with a dense core loses only its mantle: Leinhardt et al. (2012),
/// MNRAS 424, 1419. Solid moons last nearer in too.
fn moons_to_rings(planet: &mut Planetesimal, mut events_log: Option<&mut AccreteEvents>) {
    let mut next_moons = Vec::new();
    for m in planet.moons.iter_mut() {
        let roche_limit = fluid_roche_limit_au(&planet.mass, &m.mass, &m.radius);
        let moon_perhelion = perihelion_distance(&m.a, &m.e);
        if moon_perhelion <= roche_limit {
            let ring = Ring::from_planet(roche_limit, m);
            ring.event(
                format!("moon_to_ring:{}:{}", planet.id, m.id).as_str(),
                events_log.as_deref_mut(),
            );
            planet.rings.push(ring);
        } else {
            next_moons.push(m.clone());
        }
    }

    planet.moons = next_moons;
}

fn stellar_dust_limit(stellar_mass_ratio: &f64) -> f64 {
    200.0 * stellar_mass_ratio.powf(1.0 / 3.0)
}

/// "...the semimajor axes of planetary nuclei can never be greater than 50 distance units, which effectively sets an outer boundary to the problem. An inner boundary was also established, arbitrarily at 0.3 distance unit. (More than 92 percent of the total cloud mass lies between these bounds.)"
fn outermost_planet(stellar_mass_ratio: &f64) -> f64 {
    50.0 * stellar_mass_ratio.powf(0.33)
}

///
/// Planets do not move here once formed, so none end up closer in. Around stars of less than about 0.6 solar
/// masses part of the habitable zone is nearer than this, and at 0.1 all of it. That none are found there
/// says nothing about real red dwarfs, some of which have planets there.
fn innermost_planet(stellar_mass_ratio: &f64) -> f64 {
    0.3 * stellar_mass_ratio.powf(0.33)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::consts::EARTH_MASSES_PER_SOLAR_MASS;

    fn body(a: f64, mass: f64, radius: f64) -> Planetesimal {
        let mut body = Planetesimal::new(&0.3, &50.0, &mut ChaCha8Rng::seed_from_u64(1));
        body.a = a;
        body.e = 0.0;
        body.mass = mass;
        body.radius = radius;
        body
    }

    /// Whether an Earth and a body of the Moon's mass and radius, this far apart, collide.
    fn collide(distance_km: f64) -> [bool; 2] {
        let earth = body(1.0, 3.0e-6, 6371.0);
        let moon = body(1.0 + distance_km / KM_PER_AU, 3.7e-8, 1737.0);
        // In either order.
        [(&earth, &moon), (&moon, &earth)].map(|(first, second)| {
            let (mut p, mut prev_p) = (first.clone(), second.clone());
            let mut rng = ChaCha8Rng::seed_from_u64(1);
            planetesimals_intersect(&mut p, &mut prev_p, &1.0, &1.0, &mut rng, None);
            prev_p.has_collision
        })
    }

    #[test]
    fn bodies_collide_within_twice_the_roche_limit_of_the_smaller_one() {
        // The limit is about 9500 km. With the larger body's radius it would be about 35,000 km.
        assert_eq!(collide(15_000.0), [true, true]);
        assert_eq!(collide(30_000.0), [false, false]);
    }

    /// Two halves of an Earth on either side of the snow line, one of rock and one with ice.
    #[test]
    fn the_order_of_two_merging_bodies_changes_nothing() {
        let earths = |n: f64| n / EARTH_MASSES_PER_SOLAR_MASS;
        let (mut rock, mut ice) = (
            body(3.999_999, earths(0.5), 5000.0),
            body(4.000_001, earths(0.5), 5000.0),
        );
        (rock.e, ice.e) = (0.05, 0.05);
        (rock.ice_share, ice.ice_share) = (0.0, 0.5);
        let next_encounter = [(&rock, &ice), (&ice, &rock)].map(|(first, second)| {
            let mut merged = coalesce_two_planets(first, second, &1.0, None);
            assert_eq!(merged.ice_share, 0.25);
            let radius = merged.radius;
            let mut neighbor = body(merged.a + 24_000.0 / KM_PER_AU, earths(2.0), 7900.0);
            neighbor.e = merged.e;
            let mut rng = ChaCha8Rng::seed_from_u64(1);
            planetesimals_intersect(&mut merged, &mut neighbor, &1.0, &1.0, &mut rng, None);
            (radius, neighbor.mass, neighbor.moons.len())
        });
        assert_eq!(next_encounter[0], next_encounter[1]);
    }

    #[test]
    fn a_red_giant_swallows_the_planets_it_reaches() {
        // An example, not a model of the Sun: that will be about 1.2 AU in radius, by Schröder and Smith
        // (2008), MNRAS 386, 155, table 1.
        let of = |seed, light, temp| {
            let mut accrete = crate::Accrete::new(seed);
            accrete.stellar_mass = 1.0;
            accrete.stellar_luminosity = Some(light);
            accrete.stellar_surface_temp = Some(temp);
            accrete.planetary_system()
        };
        // In 168 a planet swells into its ring in the giant's light, which adds to its mass.
        for seed in [0, 168] {
            let (young, giant) = (of(seed, 1.0, 5772.0), of(seed, 2500.0, 3500.0));
            let radius = giant.primary_star.stellar_radius_au;
            assert!((0.63..0.64).contains(&radius), "{radius}");
            let mut left = young.planets.clone();
            left.retain(|p| p.a * (1.0 - p.e) > radius);
            assert!(!left.is_empty() && left.len() < young.planets.len());
            assert_eq!(left.len(), giant.planets.len());
            for (before, after) in left.iter().zip(&giant.planets) {
                assert_eq!(
                    (&before.id, before.a, before.e),
                    (&after.id, after.a, after.e)
                );
                let [was, is] = [before, after]
                    .map(|p| p.mass + p.rings.iter().map(|ring| ring.mass).sum::<f64>());
                assert!((is / was - 1.0).abs() < 1.0e-12, "{}", before.id);
            }
        }
    }

    /// Schröder and Smith (2008), MNRAS 386, 155: the Sun will lose 0.332 of its mass as a giant, and the
    /// Earth's orbit, but for tides, will grow in inverse proportion to what is left.
    #[test]
    fn the_earth_moves_out_as_far_as_others_find() {
        let sun = PrimaryStar::observed(0.668, Some(2730.0), Some(2602.0), Some(1.217e10))
            .with_initial_mass(1.0)
            .unwrap();
        let mut earth = body(1.0, 3.0e-6, 6371.0);
        earth.e = 0.0167;
        earth.widen_orbit(&sun);
        assert!((1.49..1.51).contains(&earth.a), "{} AU", earth.a);
        assert_eq!((earth.e, earth.distance_to_primary_star), (0.0167, earth.a));
    }

    #[test]
    fn planets_of_an_old_star_are_those_of_the_star_it_was() {
        for seed in 0..10 {
            let of = |mass, initial| {
                let mut accrete = crate::Accrete::new(seed);
                accrete.stellar_mass = mass;
                accrete.stellar_initial_mass = initial;
                accrete.stellar_age = Some(1.1e10);
                accrete.stellar_luminosity = Some(0.01);
                accrete.stellar_surface_temp = Some(8000.0);
                accrete.planetary_system().planets
            };
            let (before, after) = (of(2.0, None), of(0.5, Some(2.0)));
            assert_eq!(before.len(), after.len());
            for (before, after) in before.iter().zip(&after) {
                let wider = (2.0 + after.mass) / (0.5 + after.mass);
                assert!((after.a / before.a / wider - 1.0).abs() < 1.0e-12);
                assert_eq!((&before.id, before.e), (&after.id, after.e));
                let ratio = after.orbital_period_days / before.orbital_period_days;
                // The square of the mass of both together.
                assert!((ratio / wider.powi(2) - 1.0).abs() < 1.0e-9, "{ratio}");
                for moon in &after.moons {
                    assert_eq!(moon.distance_to_primary_star, after.a);
                }
            }
        }
    }

    #[test]
    fn working_out_a_system_again_moves_no_orbit() {
        for seed in 0..5 {
            let mut accrete = crate::Accrete::new(seed);
            accrete.stellar_mass = 0.5;
            accrete.stellar_initial_mass = Some(2.0);
            // Saved and loaded, which can round the last digit.
            let saved = serde_json::to_string(&accrete.planetary_system()).unwrap();
            let system: System = serde_json::from_str(&saved).unwrap();
            let mut again = system.clone();
            again.process_planets(&mut ChaCha8Rng::seed_from_u64(7));
            assert_eq!(system.planets.len(), again.planets.len());
            for (once, twice) in system.planets.iter().zip(&again.planets) {
                let orbit = |p: &Planetesimal| [p.a, p.b, p.e, p.orbital_period_days, p.mass];
                for (once, twice) in orbit(once).into_iter().zip(orbit(twice)) {
                    assert!((once / twice - 1.0).abs() < 1.0e-12, "{once} {twice}");
                }
            }
        }
    }

    #[test]
    fn a_companion_as_heavy_as_the_star_holds_on_to_it() {
        let star = PrimaryStar::new(0.5).with_initial_mass(2.0).unwrap();
        let mut heavy = body(1.0, 0.5, 70000.0);
        heavy.widen_orbit(&star);
        assert!((heavy.a - 2.5).abs() < 1.0e-12);
    }

    #[test]
    fn working_out_a_system_again_moves_no_ring() {
        let mut rings = 0;
        for seed in 0..20 {
            // Saved and loaded, which can round the last digit.
            let system = crate::Accrete::new(seed).planetary_system();
            let saved = serde_json::to_string(&system).unwrap();
            let system: System = serde_json::from_str(&saved).unwrap();
            let mut again = system.clone();
            again.process_planets(&mut ChaCha8Rng::seed_from_u64(7));
            assert_eq!(system.planets.len(), again.planets.len());
            for (once, twice) in system.planets.iter().zip(&again.planets) {
                let same = |a: f64, b: f64| (a / b - 1.0).abs() < 1.0e-12;
                assert!(same(once.mass, twice.mass));
                assert_eq!(once.rings.len(), twice.rings.len());
                for (once, twice) in once.rings.iter().zip(&twice.rings) {
                    assert!(same(once.edges().0, twice.edges().0));
                    assert!(same(once.edges().1, twice.edges().1));
                    assert_eq!(once.mass, twice.mass);
                }
                rings += once.rings.len();
            }
        }
        assert!(rings > 50, "{rings}");
    }

    #[test]
    fn a_planet_that_touches_the_surface_is_swallowed() {
        let mut system = crate::Accrete::new(1).planetary_system();
        let surface = system.primary_star.stellar_radius_au;
        let touching = body(surface, 3.0e-6, 6371.0);
        let above = body(surface * (1.0 + 1.0e-9), 3.0e-6, 6371.0);
        system.planets = vec![touching, above.clone()];
        system.process_planets(&mut ChaCha8Rng::seed_from_u64(7));
        assert_eq!(system.planets.len(), 1);
        assert_eq!(system.planets[0].a, above.a);
    }

    #[test]
    fn a_star_can_swallow_every_planet() {
        let mut accrete = crate::Accrete::new(0);
        accrete.stellar_luminosity = Some(1.0e9);
        accrete.stellar_surface_temp = Some(3000.0);
        accrete.events_log = Some(vec![]);
        let system = accrete.planetary_system();
        assert!(system.primary_star.stellar_radius_au > system.planetesimal_outer_bound);
        assert_eq!(system.planets, []);
    }

    #[test]
    fn an_orbit_that_dips_into_the_star_is_swallowed_and_changes_no_other_planet() {
        let start = crate::Accrete::new(1).planetary_system();
        let mut with_more = start.clone();
        let surface = start.primary_star.stellar_radius_au;
        let extra = |a: f64, e: f64| {
            let mut planet = body(a, 3.0e-6, 6371.0);
            (planet.id, planet.e) = (format!("extra {e}"), e);
            planet
        };
        with_more.planets.insert(0, extra(10.0 * surface, 0.95));
        with_more.planets.insert(0, extra(10.0 * surface, 0.8));
        let finish = |mut system: System| {
            system.process_planets(&mut ChaCha8Rng::seed_from_u64(7));
            system.planets
        };
        let (planets, mut more) = (finish(start), finish(with_more));
        assert_eq!(more.remove(0).id, "extra 0.8");
        assert_eq!(more, planets);
    }

    #[test]
    fn the_real_moon_is_within_the_limit_and_generated_ones_are_too() {
        let earth = body(1.0, 3.0e-6, 6378.0);
        let limit = outermost_moon(&earth, &1.0, 0.055);
        assert!((0.0026..0.006).contains(&limit), "{limit} AU");

        let mut moons = 0;
        for seed in 0..20 {
            let system = crate::Accrete::new(seed).planetary_system();
            for planet in &system.planets {
                for moon in &planet.moons {
                    let star = &system.primary_star.stellar_mass;
                    assert!(moon.a > 0.0 && moon.a <= outermost_moon(planet, star, moon.e));
                    moons += 1;
                }
            }
        }
        assert!(moons > 50, "{moons}");
    }

    /// Two moons of 50 Earths with gas, round a planet of five Jupiters where Jupiter is. Taken to be as near
    /// the Sun as they are to the planet, they swelled and broke up into a ring.
    #[test]
    fn merging_moons_get_the_light_that_falls_on_their_planet() {
        let mass = 50.0 / EARTH_MASSES_PER_SOLAR_MASS;
        let mut moon = body(0.002_65, mass, 50_000.0);
        moon.is_moon = true;
        moon.is_gas_giant = true;
        moon.distance_to_primary_star = 5.0;
        let merged = coalesce_two_planets(&moon, &moon, &1.0, None);
        assert_eq!(
            merged.radius,
            size::radius_km(2.0 * mass, true, 0.0, 5.0, 1.0)
        );

        let mut planet = body(5.0, 0.005, 75_000.0);
        planet.moons = vec![merged];
        moons_to_rings(&mut planet, None);
        assert_eq!((planet.moons.len(), planet.rings.len()), (1, 0));
    }

    /// A rocky moon of a giant used to leave its ring inside the giant, which is much less dense.
    #[test]
    fn a_ring_is_where_its_moon_broke_up_and_outside_the_planet() {
        let mut planet = body(5.2, 9.55e-4, 71_492.0);
        // Io, on an orbit that it would not survive, and where it is.
        let io = |a_km: f64| {
            let mut io = body(a_km / KM_PER_AU, 4.49e-8, 1821.6);
            io.is_moon = true;
            io
        };
        planet.moons = vec![io(120_000.0), io(421_700.0)];
        moons_to_rings(&mut planet, None);
        assert_eq!((planet.moons.len(), planet.rings.len()), (1, 1));
        let radii = planet.rings[0].a * KM_PER_AU / planet.radius;
        assert!((1.7..1.75).contains(&radii), "{radii}");

        // One left where the planet has grown to.
        let mut low = planet.rings[0].clone();
        low.a = 60_000.0 / KM_PER_AU;
        planet.rings.push(low);
        planet.is_gas_giant = true;
        let mass = planet.mass + planet.rings[1].mass;
        finish_planet(&mut planet, &PrimaryStar::new(1.0), 1);
        assert_eq!((planet.rings.len(), planet.mass), (1, mass));

        let mut rings = 0;
        for seed in 0..20 {
            for planet in crate::Accrete::new(seed).planetary_system().planets {
                for ring in &planet.rings {
                    assert!(ring.edges().0 * KM_PER_AU > 1.1 * planet.radius);
                    // None is much heavier for its planet than Saturn's.
                    assert!(ring.mass < 3.0e-7 * planet.mass, "{ring:?}");
                    rings += 1;
                }
            }
        }
        assert!(rings > 50, "{rings}");
    }

    /// Seed 132 has a planet of 82 Earths with a ring of 4.6 Earths. The ring's mass used to vanish.
    #[test]
    fn a_ring_that_falls_makes_its_planet_heavier() {
        let mut accrete = crate::Accrete::new(132);
        accrete.stellar_mass = 1.0;
        accrete.events_log = Some(vec![]);
        let system = accrete.planetary_system();
        let planet = system.planets.iter().find(|p| p.id == "m8dWiXh").unwrap();
        assert!((86.0..87.0).contains(&planet.earth_masses));

        // Everything else follows from the new mass.
        let star = &system.primary_star;
        let mut again = planet.clone();
        finish_planet(&mut again, star, 1);
        assert_eq!(
            (
                again.mass,
                again.radius,
                again.density,
                again.surface_accel,
                again.hill_sphere
            ),
            (
                planet.mass,
                planet.radius,
                planet.density,
                planet.surface_accel,
                planet.hill_sphere
            )
        );
        assert_eq!(
            (again.rings, again.moons.len()),
            (planet.rings.clone(), planet.moons.len())
        );
    }

    #[test]
    fn dwarf_planets_are_told_by_their_final_mass_and_orbit() {
        // Just too light to clear its orbit, until a ring of 5% of its mass falls on it. And the other way
        // round: one that was marked as clearing its orbit, but does not.
        let dwarf = 0.99 / 807.0 / EARTH_MASSES_PER_SOLAR_MASS;
        for (ring_mass, was_dwarf, score) in [(0.05 * dwarf, true, 1.0395), (0.0, false, 0.99)] {
            let mut planet = body(1.0, dwarf, 0.0);
            planet.is_dwarf_planet = was_dwarf;
            planet.rings.push(Ring {
                a: 1.0e-9,
                mass: ring_mass,
                width: 0.0,
                id: String::new(),
            });
            finish_planet(&mut planet, &PrimaryStar::new(1.0), 1);
            assert!((planet.orbit_clearing - score).abs() < 1.0e-9);
            assert_eq!(planet.is_dwarf_planet, score < 1.0);
        }

        // Seeds 0 to 40 of this star have planets that merged after they formed.
        for seed in 0..40 {
            let mut accrete = crate::Accrete::new(seed);
            accrete.stellar_mass = 1.2;
            for p in accrete.planetary_system().planets {
                assert_eq!(
                    p.orbit_clearing,
                    clearing_neightbourhood(&p.mass, &p.a, &1.2)
                );
                assert_eq!(p.is_dwarf_planet, p.orbit_clearing < 1.0);
            }
        }
    }

    /// A ring that brings down a second one when it falls.
    #[test]
    fn falling_rings_are_checked_again() {
        let mass = 30.0 / EARTH_MASSES_PER_SOLAR_MASS;
        let mut planet = body(5.2, mass, 0.0);
        planet.is_gas_giant = true;
        let star = PrimaryStar::new(1.0);
        let radius = |mass| size::radius_km(mass, true, 0.0, 5.2, 1.0) / KM_PER_AU;
        let (light, heavy) = (radius(mass), radius(2.0 * mass));
        assert!(heavy > 1.1 * light);
        let ring = |a: f64, mass: f64| Ring {
            a,
            mass,
            width: 1.0,
            id: String::new(),
        };
        let between = INNERMOST * (light + heavy) / 2.0;
        planet.rings = vec![
            ring(between, 1.0e-9),
            ring(light, mass),
            ring(3.0 * heavy, 1.0e-9),
        ];
        finish_planet(&mut planet, &star, 1);
        assert_eq!((planet.rings.len(), planet.mass), (1, mass + mass + 1.0e-9));
    }

    /// Nitrogen came with ice from 5.4 AU outward, and as much as Titan's from 9.6.
    #[test]
    fn a_body_keeps_its_nitrogen_wherever_it_goes() {
        let earths = |n: f64| n / EARTH_MASSES_PER_SOLAR_MASS;
        let formed = |a: f64, mass: f64| {
            let mut body = body(a, earths(mass), 5000.0);
            body.take_up_ice(&1.0);
            body
        };
        let share = |a: f64| formed(a, 1.0).nitrogen_share;
        assert_eq!((share(5.2), share(9.7)), (0.0, 1.0));
        assert!((share(6.9) - 0.46).abs() < 0.01 && (share(7.9) - 0.69).abs() < 0.01);

        // Captured by a giant farther out.
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let planet = capture_moon(formed(7.9, 300.0), formed(6.9, 0.02), &1.0, &mut rng, None);
        assert_eq!(planet.moons[0].nitrogen_share, share(6.9));
        // And after its climate is worked out, twice.
        let star = PrimaryStar::new(1.0);
        let mut moon = planet.moons[0].clone();
        for _ in 0..2 {
            moon.derive_planetary_environment(&star, &planet.mass, &mut rng);
            assert_eq!(moon.nitrogen_share, share(6.9));
        }

        // Merged with a body three times as heavy.
        for (first, second) in [(5.2, 9.7), (9.7, 5.2)] {
            let mass = |a: f64| if a > 9.0 { 3.0 } else { 1.0 };
            let (first, second) = (formed(first, mass(first)), formed(second, mass(second)));
            let merged = coalesce_two_planets(&first, &second, &1.0, None);
            assert!((merged.nitrogen_share - 0.75).abs() < 1.0e-12);
        }
    }

    #[test]
    fn moons_move_with_a_planet_that_merges() {
        let mass = 10.0 / EARTH_MASSES_PER_SOLAR_MASS;
        let mut planet = body(5.0, mass, 12_000.0);
        let mut moon = body(0.01, 1.0e-9, 500.0);
        moon.is_moon = true;
        moon.distance_to_primary_star = 5.0;
        planet.moons.push(moon);
        let merged = coalesce_two_planets(&planet, &body(5.001, mass, 12_000.0), &1.0, None);
        assert!(merged.a > 5.0);
        assert_eq!(merged.distance_to_primary_star, merged.a);
        assert_eq!(merged.moons[0].distance_to_primary_star, merged.a);
    }

    #[test]
    fn the_order_and_number_of_moons_change_no_other_moon() {
        let start = crate::Accrete::new(1).planetary_system();
        let of = |change: fn(&mut Vec<Planetesimal>)| {
            let mut system = start.clone();
            change(&mut system.planets[7].moons);
            system.process_planets(&mut ChaCha8Rng::seed_from_u64(7));
            let mut moons = system.planets[7].moons.clone();
            moons.sort_by(|a, b| a.id.cmp(&b.id));
            moons
        };
        let moons = of(|_| {});
        assert_eq!(moons.len(), 3);
        assert_eq!(of(|m| m.reverse()), moons);
        // One that is let go, and one that stays.
        assert_eq!(of(|m| add_first(m, 1.0e6)), moons);
        let mut one_more = of(|m| add_first(m, m[0].a));
        one_more.retain(|moon| moon.id != "extra");
        assert_eq!(one_more, moons);
        // One fewer.
        let fewer = of(|m| drop(m.remove(0)));
        assert_eq!(fewer.len(), 2);
        assert!(fewer.iter().all(|moon| moons.contains(moon)));
    }

    fn add_first(moons: &mut Vec<Planetesimal>, a: f64) {
        let mut moon = moons[0].clone();
        (moon.id, moon.a) = ("extra".into(), a);
        moons.insert(0, moon);
    }

    #[test]
    fn a_moon_more_changes_no_other_body() {
        let mut system = crate::Accrete::new(1).planetary_system();
        let mut with_moon = system.clone();
        let moon = |a: f64| {
            let mut moon = body(a, 1.0e-9, 500.0);
            moon.is_moon = true;
            moon
        };
        // One that stays and one that is let go.
        let near = 0.1 * outermost_moon(&system.planets[0], &1.0, 0.0);
        with_moon.planets[0].moons.extend([moon(near), moon(1.0)]);
        for s in [&mut system, &mut with_moon] {
            s.process_planets(&mut ChaCha8Rng::seed_from_u64(7));
        }
        let moons = [&system, &with_moon].map(|s| s.planets[0].moons.len());
        assert_eq!(moons[0] + 1, moons[1]);
        with_moon.planets[0].moons.pop();
        assert_eq!(system, with_moon);
    }

    /// The share of moons that cross the Hill radius within 100 orbits of a planet of a thousandth of its
    /// star's mass, started on round orbits this many Hill radii wide at 16 places. Gravity of the star
    /// and planet alone, in the frame that turns with them.
    fn escapes(hill_radii: f64) -> usize {
        let mu: f64 = 1.0e-3 / 1.001;
        let hill = (mu / (3.0 * (1.0 - mu))).cbrt();
        let a = hill_radii * hill;
        let pull = |s: [f64; 4]| {
            let [x, y, vx, vy] = s;
            let star = (1.0 - mu) / (x + mu).hypot(y).powi(3);
            let planet = mu / (x - 1.0 + mu).hypot(y).powi(3);
            [
                vx,
                vy,
                2.0 * vy + x - star * (x + mu) - planet * (x - 1.0 + mu),
                -2.0 * vx + y - (star + planet) * y,
            ]
        };
        let month = std::f64::consts::TAU * (a.powi(3) / mu).sqrt();
        let escapes = |start: usize| {
            let (sin, cos) = (std::f64::consts::TAU * start as f64 / 16.0).sin_cos();
            let speed = (mu / a).sqrt() - a;
            let mut s = [1.0 - mu + a * cos, a * sin, -speed * sin, speed * cos];
            let mut time = 0.0;
            while time < 100.0 * std::f64::consts::TAU {
                let r = (s[0] - 1.0 + mu).hypot(s[1]);
                if r > hill {
                    return true;
                }
                // Runge-Kutta, in smaller steps near the planet.
                let step = month / 256.0 * (r / a).powf(1.5).min(1.0);
                let ahead = |k: [f64; 4], by: f64| std::array::from_fn(|i| s[i] + by * k[i]);
                let k1 = pull(s);
                let k2 = pull(ahead(k1, step / 2.0));
                let k3 = pull(ahead(k2, step / 2.0));
                let k4 = pull(ahead(k3, step));
                s = std::array::from_fn(|i| {
                    s[i] + step / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
                });
                time += step;
            }
            false
        };
        (0..16).filter(|&start| escapes(start)).count()
    }

    #[test]
    fn moons_within_the_limit_stay_and_moons_beyond_it_may_not() {
        let mut planet = body(1.0, 1.0e-3, 70_000.0);
        planet.e = 0.0;
        let hill = (1.0e-3_f64 / 3.0).cbrt();
        let limit = outermost_moon(&planet, &1.0, 0.0) / hill;
        assert_eq!(escapes(limit), 0);
        // Where moons were allowed before.
        assert!(escapes(0.489) > 12);
    }
}
