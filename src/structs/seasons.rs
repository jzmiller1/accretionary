//! How warm and how cold it gets, by day and by night and over the year.
//!
//! With air, the seasons come from an energy balance: the starlight each latitude gets, less what the air
//! carries away to others and what sea, air and ground store until later in the year. Without air the ground is on
//! its own.

use crate::consts::*;
use crate::enviro::{eff_temp, period, stargen_day_and_night};
use crate::structs::{Planetesimal, PrimaryStar};

/// Heat to warm land and the air above it by 1 K under Earth's air, and a sea, whose upper 50 m are stirred by
/// the wind, in J/m2: Williams and Kasting (1997), Icarus 129, 254.
const LAND: f64 = 5.25e6;
const SEA: f64 = 40.0 * LAND;

/// How well Earth's air carries heat to other latitudes, in W/m2 for each K: same paper. There it grows
/// with pressure and with the square of the length of the day.
const TRANSPORT: f64 = 0.58;

/// Thermal inertia of loose dust in a vacuum, as on the Moon and Mercury, and of the ground on Mars, in
/// J/(m2 K s^1/2). Round values.
const DUST: f64 = 50.0;
const GROUND: f64 = 250.0;

/// Below this many K, dust stores less, as its grains pass heat on by radiation, which grows with the cube
/// of the temperature. That gives a thermal inertia that falls with the temperature to the power 1.5. Lellouch et al. (2013),
/// A&A 557, A60, measured 2.5 in the Kuiper belt, where it is about 40 K, and this gives 3. They expect a power nearer 2. Jupiter's
/// moons have 50 to 70, more than the 16 this gives. The temperature is a round value, near the Moon's average.
const COLD_DUST: f64 = 250.0;

/// Heat from inside a rocky body in W/m2, which is all a side gets that never sees its star. A round
/// value between the Moon's and Earth's.
const INNER_HEAT: f64 = 0.03;

/// A temperature this many times the average gives off as much as the warmest spot of a body that
/// turns slowly takes in, with the star overhead: four times the average starlight.
const STAR_OVERHEAD: f64 = std::f64::consts::SQRT_2;

/// The same for the equator of an upright body that turns so fast that day and night are equally warm: 4/pi
/// times the average starlight.
const FAST_EQUATOR: f64 = 1.0623;

/// Average over the lit half of a body that turns slowly.
const LIT_HALF: f64 = 0.8 * STAR_OVERHEAD;

/// Sets the average temperatures of day and night, and the hottest and coldest of the year.
///
/// The hottest is that of the warmest latitude on its warmest day, by day. The coldest is that of the coldest
/// latitude by night. Places differ more than this: Earth's records are 330 and 184 K. Without air there are no
/// latitudes: see `without_air`. The average is never outside the extremes.
pub(crate) fn set_temperatures(planet: &mut Planetesimal, star: &PrimaryStar, star_distance: f64) {
    // A moon has the seasons of its planet. How stretched the planet's orbit is, is not known here.
    let (e, year) = if planet.is_moon {
        let days = period(&star_distance, &0.0, &star.stellar_mass);
        (0.0, days * HOURS_PER_DAY * SECONDS_PER_HOUR)
    } else {
        let days = planet.orbital_period_days;
        (planet.e, days * HOURS_PER_DAY * SECONDS_PER_HOUR)
    };
    if planet.is_gas_giant || planet.surface_pressure_bar > 0.0 {
        let light = star.stellar_luminosity.sqrt();
        let absorbed = SIGMA * eff_temp(&light, &star_distance, &planet.albedo).powi(4);
        with_air(planet, absorbed, e, year);
    } else {
        without_air(planet, e, year);
    }
}

/// Only day and night, and how stretched the orbit is: there are no seasons here. The tilt decides
/// no more than which way the body turns. So the poles of an upright body can be colder than its coldest, and those of
/// one on its side warmer than its hottest.
fn without_air(planet: &mut Planetesimal, e: f64, year: f64) {
    let mean = planet.surface_temp_kelvin;
    let dust = DUST * (mean / COLD_DUST).min(1.0).powf(1.5);
    let turn = planet.day_hours * SECONDS_PER_HOUR;
    let backwards = planet.axial_tilt > 90.0;
    // From noon to noon.
    let turns_a_second = 1.0 / turn - if backwards { -1.0 } else { 1.0 } / year;
    let day = if planet.is_tidally_locked && !planet.is_moon {
        f64::INFINITY
    } else {
        1.0 / turns_a_second.abs()
    };

    // The ground evens out day and night where it stores much heat next to what it radiates away: the
    // thermal parameter of asteroids, Spencer et al. (1989), Icarus 78, 337.
    let radiated = SIGMA * (STAR_OVERHEAD * mean).powi(3);
    let evened = dust * (2.0 * PI / day).sqrt() / radiated;
    let slow = 1.0 / (1.0 + evened);

    // What comes up out of the ground a while after sunset, for ground as warm below as the average.
    let after = |seconds: f64| {
        let heat = dust * mean / (PI * seconds).sqrt() + INNER_HEAT;
        let cooled = (heat / SIGMA).powf(0.25);
        // Never above the average, and equal to it for a body that turns fast.
        mean * cooled / (mean.powi(8) + cooled.powi(8)).powf(0.125)
    };
    planet.day_temp_kelvin = mean * (1.0 + (LIT_HALF - 1.0) * slow);
    planet.night_temp_kelvin = after(day / 4.0);
    let noon = FAST_EQUATOR + (STAR_OVERHEAD - FAST_EQUATOR) * slow;
    planet.max_temp_kelvin = mean * noon / (1.0 - e).sqrt();
    planet.min_temp_kelvin = after(day / 2.0);
}

/// `absorbed` is the average starlight taken in, in W/m2, and `year` is in seconds.
fn with_air(planet: &mut Planetesimal, absorbed: f64, e: f64, year: f64) {
    let mean = planet.surface_temp_kelvin;
    // StarGen's formula can put both a little on one side of the average, under thick air.
    let (day, night) = stargen_day_and_night(planet);
    (planet.day_temp_kelvin, planet.night_temp_kelvin) = (day.max(mean), night.min(mean));

    // A giant's own heat does not change with the seasons. It has no surface, so this is for the air down to 1 bar.
    let (bar, sea, given_off) = if planet.is_gas_giant {
        (1.0, 0.0, SIGMA * mean.powi(4))
    } else {
        (planet.surface_pressure_bar, planet.hydrosphere, absorbed)
    };
    let gravity = planet.surface_accel / EARTH_ACCELERATION;
    let seasons = Seasons {
        cooling: 4.0 * given_off / mean,
        transport: TRANSPORT * bar * (planet.day_hours / HOURS_PER_DAY).powi(2),
        sea,
        year,
        land: LAND * bar / gravity + GROUND * (year / (2.0 * PI)).sqrt(),
    };
    let (warmest, coldest) = seasons.extremes(absorbed, e, planet.axial_tilt.to_radians());
    // Relative to the average, starlight that is missing cools a little more than the straight line says and
    // starlight that is added warms less.
    let relative = |change: f64| {
        let part = change / given_off;
        if part > 0.0 {
            (1.0 + part).powf(0.25)
        } else {
            (1.0 + part / 4.0).max(0.1)
        }
    };
    planet.max_temp_kelvin = relative(warmest) * planet.day_temp_kelvin;
    planet.min_temp_kelvin = relative(coldest) * planet.night_temp_kelvin;
}

struct Seasons {
    /// More heat radiated away for each K, in W/m2.
    cooling: f64,
    transport: f64,
    /// Share of the surface under water.
    sea: f64,
    /// Seconds.
    year: f64,
    /// Heat to warm land by 1 K, in J/m2.
    land: f64,
}

impl Seasons {
    /// How much of a change in starlight that has `n` nodes from pole to pole and comes `times` a year is felt, as
    /// its parts in step with it and a quarter late. Land and sea share their air, so what is felt is
    /// their average.
    fn felt(&self, n: f64, times: f64) -> (f64, f64) {
        let spread = self.cooling + n * (n + 1.0) * self.transport;
        let one = |capacity: f64| {
            let stored = times * 2.0 * PI / self.year * capacity;
            let size = self.cooling / (spread.powi(2) + stored.powi(2));
            (size * spread, size * stored)
        };
        let (land, sea) = (one(self.land), one(self.land + SEA));
        (
            land.0 + (sea.0 - land.0) * self.sea,
            land.1 + (sea.1 - land.1) * self.sea,
        )
    }

    /// How much of the change in starlight along a stretched orbit is felt by the whole planet: the time since it was nearest
    /// its star, in radians of the year, and the change from the average.
    ///
    /// Land and sea each take a set share of the difference between what they take in and give off, so
    /// what they give off never falls outside the range of the starlight.
    fn felt_along_the_orbit(&self, e: f64) -> Vec<(f64, f64)> {
        let steps = starlight(e);
        let felt = |capacity: f64| {
            let rate = self.cooling * self.year / (2.0 * PI * capacity);
            let follow = |start: f64| -> Vec<f64> {
                let mut warmth = start;
                let step = |(length, light): &(f64, f64)| {
                    let change = light - 1.0;
                    warmth = change + (warmth - change) * (-rate * length).exp();
                    warmth
                };
                steps.iter().map(step).collect()
            };
            // It begins each year as it ended the last.
            let from_nothing = follow(0.0).last().copied().unwrap_or(0.0);
            follow(from_nothing / -(-2.0 * PI * rate).exp_m1())
        };
        let mut time = 0.0;
        felt(self.land)
            .into_iter()
            .zip(felt(self.land + SEA))
            .zip(&steps)
            .map(|((land, sea), (length, _))| {
                time += length;
                (time, land + (sea - land) * self.sea)
            })
            .collect()
    }

    /// The largest and smallest change from the average in what is given off, over all latitudes and the year.
    ///
    /// The change with distance is that of the real orbit. The rest is worked out as on a round one: the day's average
    /// starlight at the sine of latitude x, with the star at declination d, is `1/4 + x sin(d)/2 + 5/16
    /// P2(x) P2(sin d)` and terms that are left out, of the light that falls straight down (North et al. 1981,
    /// Rev. Geophys. 19, 91, use the same series). The planet is taken to be nearest its star at midsummer
    /// in the north, which gives the largest extremes.
    fn extremes(&self, absorbed: f64, e: f64, tilt: f64) -> (f64, f64) {
        let sine = tilt.sin();
        let (summer, half_year) = (self.felt(1.0, 1.0), self.felt(2.0, 2.0));
        let lasting = 1.25 * (0.75 * sine.powi(2) - 0.5) * self.felt(2.0, 0.0).0;
        let (mut most, mut least) = (f64::MIN, f64::MAX);
        for (time, everywhere) in self.felt_along_the_orbit(e) {
            let (s1, c1) = time.sin_cos();
            let (s2, c2) = (2.0 * s1 * c1, c1 * c1 - s1 * s1);
            let hemisphere = 2.0 * sine * (summer.0 * c1 + summer.1 * s1);
            let twice = half_year.0 * c2 + half_year.1 * s2;
            let belts = lasting + 1.25 * 0.75 * sine.powi(2) * twice;
            for x in -4..=4 {
                let x = f64::from(x) / 4.0;
                let change = everywhere + hemisphere * x + belts * (1.5 * x * x - 0.5);
                (most, least) = (most.max(change), least.min(change));
            }
        }
        (most * absorbed, least * absorbed)
    }
}

/// Starlight along an orbit, from the point nearest the star and all the way round: how long each step lasts, in radians of the
/// year, and its light, where the average of the year is 1.
///
/// By Kepler's second law the light that falls on a planet in a step is in proportion to the angle it goes
/// round the star. So the shape is exact: each step has its true share of the year's light, for any eccentricity up to 0.999.
///
/// The total is not. A stretched orbit gets more light over a year than a round one of the same size, by
/// 1 / sqrt(1 - e^2): 2% more at 0.2 and 11% at 0.43. The average temperature leaves this out, so it is left out here too.
fn starlight(e: f64) -> Vec<(f64, f64)> {
    const STEPS: i32 = 240;
    // An orbit that is not closed has no year. This is as far as it goes.
    let e = e.clamp(0.0, 0.999);
    let beta = e / (1.0 + (1.0 - e * e).sqrt());
    // Time and angle at each of a number of even steps in eccentric anomaly, which are short in time near the star.
    let at = |step: i32| {
        let anomaly = 2.0 * PI * f64::from(step) / f64::from(STEPS);
        let (sin, cos) = anomaly.sin_cos();
        let angle = anomaly + 2.0 * (beta * sin / (1.0 - beta * cos)).atan();
        (anomaly - e * sin, angle)
    };
    (0..STEPS)
        .map(|step| {
            let (from, to) = (at(step), at(step + 1));
            let length = to.0 - from.0;
            (length, (to.1 - from.1) / length)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    /// A body of the Sun with its real orbit (AU), radius (km), day (hours), tilt, average temperature (K), pressure
    /// (bar), sea and albedo.
    #[derive(Clone, Copy)]
    struct Real {
        a: f64,
        e: f64,
        earths: f64,
        radius: f64,
        hours: f64,
        tilt: f64,
        temp: f64,
        bar: f64,
        sea: f64,
        albedo: f64,
    }

    #[rustfmt::skip]
    const MERCURY: Real = Real { a: 0.387, e: 0.2056, earths: 0.055, radius: 2440.0, hours: 1407.6, tilt: 0.03, temp: 440.0, bar: 0.0, sea: 0.0, albedo: 0.07 };
    #[rustfmt::skip]
    const MOON: Real = Real { a: 1.0, e: 0.0167, earths: 0.0123, radius: 1737.0, hours: 655.7, tilt: 1.5, temp: 270.0, bar: 0.0, sea: 0.0, albedo: 0.11 };
    #[rustfmt::skip]
    const CALLISTO: Real = Real { a: 5.203, e: 0.0, earths: 0.018, radius: 2410.0, hours: 400.5, tilt: 3.1, temp: 116.0, bar: 0.0, sea: 0.0, albedo: 0.2 };
    #[rustfmt::skip]
    const VENUS: Real = Real { a: 0.723, e: 0.007, earths: 0.815, radius: 6052.0, hours: 5832.0, tilt: 177.4, temp: 737.0, bar: 92.0, sea: 0.0, albedo: 0.76 };
    #[rustfmt::skip]
    const EARTH: Real = Real { a: 1.0, e: 0.0167, earths: 1.0, radius: 6371.0, hours: 23.93, tilt: 23.44, temp: 288.0, bar: 1.013, sea: 0.71, albedo: 0.30 };
    #[rustfmt::skip]
    const MARS: Real = Real { a: 1.524, e: 0.0934, earths: 0.107, radius: 3390.0, hours: 24.62, tilt: 25.19, temp: 210.0, bar: 0.006, sea: 0.0, albedo: 0.25 };
    #[rustfmt::skip]
    const JUPITER: Real = Real { a: 5.203, e: 0.049, earths: 317.8, radius: 69911.0, hours: 9.93, tilt: 3.1, temp: 124.0, bar: INCREDIBLY_LARGE_NUMBER, sea: 0.0, albedo: 0.5 };

    /// Coldest, night, day and hottest.
    fn temperatures(real: Real) -> [f64; 4] {
        let mut p = Planetesimal::new(&0.3, &50.0, &mut ChaCha8Rng::seed_from_u64(1));
        (p.a, p.e) = (real.a, real.e);
        p.mass = real.earths / EARTH_MASSES_PER_SOLAR_MASS;
        p.radius = real.radius;
        p.is_gas_giant = real.bar > 1.0e30;
        p.surface_accel = crate::enviro::acceleration(&p.mass, &p.radius);
        p.orbital_period_days = period(&p.a, &p.mass, &1.0);
        (p.day_hours, p.axial_tilt) = (real.hours, real.tilt);
        (p.surface_temp_kelvin, p.albedo) = (real.temp, real.albedo);
        (p.surface_pressure_bar, p.hydrosphere) = (real.bar, real.sea);
        let mut sun = PrimaryStar::new(1.0);
        sun.stellar_luminosity = 1.0;
        set_temperatures(&mut p, &sun, real.a);
        [
            p.min_temp_kelvin,
            p.night_temp_kelvin,
            p.day_temp_kelvin,
            p.max_temp_kelvin,
        ]
    }

    #[test]
    fn real_bodies_get_their_real_extremes() {
        let check = |real: Real, low: std::ops::Range<f64>, high: std::ops::Range<f64>| {
            let [coldest, .., hottest] = temperatures(real);
            assert!(
                low.contains(&coldest) && high.contains(&hottest),
                "{coldest} {hottest}"
            );
        };
        // About 100 and 700 K, and 95 and 390 K at the Moon's equator.
        check(MERCURY, 85.0..110.0, 680.0..720.0);
        check(MOON, 85.0..110.0, 375.0..395.0);
        // Callisto has 80 to 165 K.
        check(CALLISTO, 68.0..90.0, 155.0..172.0);
        // Air at a pole of Mars does not get colder than carbon dioxide freezes, 148 K, and its ground
        // about 140. The warmest ground measured was about 293 K.
        check(MARS, 120.0..150.0, 255.0..293.0);
        // Averages for a whole latitude: 210 K or more inland on Antarctica, and about 303 K.
        check(EARTH, 235.0..260.0, 298.0..310.0);
        check(JUPITER, 112.0..124.0, 124.0..135.0);
        // Venus has no seasons to speak of. The rest is day and night, which are StarGen's and too far apart.
        let [coldest, night, day, hottest] = temperatures(VENUS);
        assert!(hottest / day < 1.01 && coldest / night > 0.99);
    }

    fn range(real: Real) -> f64 {
        let [coldest, .., hottest] = temperatures(real);
        hottest - coldest
    }

    #[test]
    fn seasons_grow_with_tilt_and_shrink_with_sea() {
        let with = |tilt: f64, sea: f64| range(Real { tilt, sea, ..EARTH });
        for sea in [0.0, 0.71] {
            assert!(with(0.0, sea) < with(23.44, sea));
            assert!(with(23.44, sea) < with(45.0, sea));
            assert!(with(45.0, sea) < with(90.0, sea));
        }
        assert!(with(23.44, 0.71) < with(23.44, 0.0));
        // Turning backwards changes nothing.
        assert!((with(23.44, 0.71) - with(156.56, 0.71)).abs() < 1.0e-6);
    }

    #[test]
    fn a_stretched_orbit_has_seasons_without_a_tilt() {
        let at = |real: Real, e: f64| {
            range(Real {
                e,
                tilt: 0.0,
                ..real
            })
        };
        assert!(at(EARTH, 0.4) > at(EARTH, 0.0) + 5.0);
        assert!(at(MARS, 0.4) > at(MARS, 0.0) + 5.0);
        assert!(at(MOON, 0.4) > at(MOON, 0.0) + 5.0);
    }

    #[test]
    fn starlight_follows_kepler() {
        for e in [0.0, 0.2, 0.4, 0.6, 0.7, 0.9, 0.99] {
            let steps = starlight(e);
            let year: f64 = steps.iter().map(|(length, _)| length).sum();
            let light: f64 = steps.iter().map(|(length, light)| length * light).sum();
            assert!((year / (2.0 * PI) - 1.0).abs() < 1.0e-9);
            assert!((light / (2.0 * PI) - 1.0).abs() < 1.0e-9);
            // Nearest and farthest, for the average of the year.
            let average = 1.0 / (1.0 - e * e).sqrt();
            let nearest = 1.0 / (1.0 - e).powi(2) / average;
            let farthest = 1.0 / (1.0 + e).powi(2) / average;
            let close = |a: f64, b: f64| (a / b - 1.0).abs() < 0.03;
            assert!(close(steps[0].1, nearest), "{e}: {:?}", steps[0]);
            assert!(close(steps[120].1, farthest), "{e}: {:?}", steps[120]);
        }
        assert!(starlight(1.0).iter().all(|(_, light)| light.is_finite()));
    }

    /// With one node or none in the light, storing heat for a while takes away as much as `felt` says.
    #[test]
    fn a_nearly_round_orbit_is_felt_as_one_wave() {
        let seasons = Seasons {
            cooling: 3.3,
            transport: 0.6,
            sea: 0.7,
            year: 3.156e7,
            land: 1.0e7,
        };
        let e = 0.001;
        let (in_step, late) = seasons.felt(0.0, 1.0);
        let largest = seasons
            .felt_along_the_orbit(e)
            .iter()
            .fold(0.0_f64, |most, (_, felt)| most.max(*felt));
        assert!((largest / (2.0 * e * in_step.hypot(late)) - 1.0).abs() < 0.01);
    }

    #[test]
    fn a_very_stretched_orbit_gives_possible_temperatures() {
        for real in [EARTH, MARS, VENUS, JUPITER, MOON] {
            for e in [0.5, 0.7, 0.9, 0.99] {
                let [coldest, night, day, hottest] = temperatures(Real { e, ..real });
                let steps = [0.0, coldest, night, real.temp, day, hottest];
                assert!(steps.is_sorted() && coldest > 1.0, "{e}: {steps:?}");
                // No hotter than the ground gets with the star overhead, for day and night as far apart as here.
                assert!(hottest < day * 2.0 / (1.0 - e).sqrt(), "{e}: {steps:?}");
            }
        }
    }

    #[test]
    fn a_body_that_turns_fast_has_even_days() {
        let swing = |hours: f64| {
            let [_, night, day, _] = temperatures(Real { hours, ..MOON });
            assert!(night < 270.0 && day > 270.0);
            day - night
        };
        assert!(swing(5.0) < swing(50.0) && swing(50.0) < swing(500.0));
    }

    #[test]
    fn the_average_and_the_day_are_between_the_extremes_of_the_year_on_every_generated_body() {
        let mut bodies = 0;
        // Seed 5 with 1 solar mass had a body whose average was above its hottest.
        let sun = (0..20).map(|seed| (seed, 1.0));
        let others = (0..40).zip([0.1, 0.3, 0.7, 1.0, 1.5, 5.0, 60.0].into_iter().cycle());
        for (seed, mass) in sun.chain(others) {
            let mut accrete = crate::Accrete::new(seed);
            accrete.stellar_mass = mass;
            for planet in accrete.planetary_system().planets {
                for b in std::iter::once(&planet).chain(&planet.moons) {
                    let steps = [
                        0.0,
                        b.min_temp_kelvin,
                        b.night_temp_kelvin,
                        b.surface_temp_kelvin,
                        b.day_temp_kelvin,
                        b.max_temp_kelvin,
                        4.0 * b.surface_temp_kelvin,
                    ];
                    assert!(steps.is_sorted() && b.min_temp_kelvin > 0.0, "{steps:?}");
                    bodies += 1;
                }
            }
        }
        assert!(bodies > 500, "{bodies}");
    }
}
