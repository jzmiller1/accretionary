use crate::consts::*;
use crate::structs::planetesimal::*;

/// This function, given the orbital radius of a planet in AU, returns the orbital 'zone' of the particle.
pub fn orbital_zone(luminosity: &f64, distance_to_primary_star: f64) -> i32 {
    if distance_to_primary_star < (4.0 * luminosity.sqrt()) {
        return 1;
    } else if distance_to_primary_star < (15.0 * luminosity.sqrt()) {
        return 2;
    }
    3
}

/// The mass passed in is in units of solar masses, and the equatorial radius is in km. The density is returned in units of grams/cc.
pub fn volume_density(mass: &f64, equat_radius: &f64) -> f64 {
    let equat_radius = equat_radius * CM_PER_KM;
    let volume = (4.0 * PI * equat_radius.powf(3.0)) / 3.0;
    mass * SOLAR_MASS_IN_GRAMS / volume
}

/// Separation - Units of AU between the masses returns the period of an entire xorbit in Earth days.
pub fn period(separation: &f64, small_mass: &f64, large_mass: &f64) -> f64 {
    let period_in_years = (separation.powf(3.0) / (small_mass + large_mass)).sqrt();
    // period_in_years * planet.days_in_year
    period_in_years * DAYS_IN_A_YEAR
}

/// How a body answers to tides: its Love number k2, which says how much it bulges, and its quality
/// factor Q, which is large where little energy is lost.
fn tidal_response(planet: &Planetesimal) -> (f64, f64) {
    if !planet.is_gas_giant {
        // Rock without seas, the usual choice since Kasting et al. (1993), Icarus 101, 108. Earth's own Q is 12
        // today, because of its shallow seas, but was larger for most of its past: Barnes (2017).
        (0.3, 100.0)
    } else if get_earth_mass(planet.mass) >= 46.0 {
        // Jupiter's k2/Q is 1.1e-5: Lainey et al. (2009), Nature 459, 957.
        (0.38, 3.5e4)
    } else {
        // Rule of thumb for bodies like Uranus and Neptune.
        (0.3, 1.0e4)
    }
}

/// Day length in hours, after tides from the body it orbits have acted on the planet for `age` years.
/// `primary_mass` is in solar masses. Tides end when the planet turns once per orbit, which is a lock,
/// or when it is caught in a resonance on the way there: see `caught_turns_per_orbit`. Bodies that began slower than
/// once per orbit are sped up at the same rate, and lock when they get there.
///
/// `luck` is a random number from 0 to 1, which decides whether the planet is caught.
///
/// The first day follows from mass and size: Fogg's eq. 12, after Goldreich and Soter (1966), Icarus 5, 375.
/// The rate is that of tides with a constant phase lag, for a round orbit and no tilt: Barnes
/// (2017), Celest. Mech. Dyn. Astron. 129, 509, equation 3. The orbit does not change. Moons do not slow their planet here.
pub fn day_length(planet: &mut Planetesimal, primary_mass: &f64, age: &f64, luck: f64) -> f64 {
    planet.resonant_period = false;
    let planet_mass_in_grams = planet.mass * SOLAR_MASS_IN_GRAMS;
    let radius_in_cm = planet.radius * CM_PER_KM;
    let year_in_hours = planet.orbital_period_days * HOURS_PER_DAY;

    // Moment of inertia over mass times radius squared.
    let inertia = match planet.is_gas_giant {
        true => 0.24,
        false => 0.33,
    };

    let base_angular_velocity =
        (2.0 * J * planet_mass_in_grams / (inertia * radius_in_cm.powf(2.0))).sqrt();

    let (love_number, quality) = tidal_response(planet);
    let primary_in_grams = primary_mass * SOLAR_MASS_IN_GRAMS;
    let slowdown_per_second = 1.5 * love_number / quality
        * GRAV_CONSTANT
        * primary_in_grams.powi(2)
        * radius_in_cm.powi(3)
        / (inertia * planet_mass_in_grams * (planet.a * CM_PER_AU).powi(6));
    let change = slowdown_per_second * age * SECONDS_PER_YEAR;

    let once_per_orbit = RADIANS_PER_ROTATION / (SECONDS_PER_HOUR * year_in_hours);
    let turns_per_orbit =
        caught_turns_per_orbit(planet, base_angular_velocity / once_per_orbit, luck);
    let resonant = turns_per_orbit > 1.0;
    let end_velocity = turns_per_orbit * once_per_orbit;
    let to_go = end_velocity - base_angular_velocity;
    if change >= to_go.abs() {
        planet.resonant_period = resonant;
        return year_in_hours / turns_per_orbit;
    }
    RADIANS_PER_ROTATION / (SECONDS_PER_HOUR * (base_angular_velocity + change.copysign(to_go)))
}

/// Chance that a rocky body whose spin is slowing down is caught when it turns this many times per orbit, for eccentricities
/// a twentieth apart from 0. Read from figure 8 (left) of Makarov (2012), ApJ 752, 73, to about 0.02. Beyond the
/// last, none gets past.
const CAUGHT: [(f64, &[f64]); 3] = [
    (
        2.5,
        &[0.0, 0.0, 0.0, 0.02, 0.05, 0.13, 0.30, 0.52, 0.76, 1.0],
    ),
    (2.0, &[0.0, 0.0, 0.03, 0.11, 0.28, 0.52, 0.78, 1.0]),
    (1.5, &[0.0, 0.12, 0.37, 0.69, 1.0]),
];

/// How many times a body turns per orbit when tides are done with it, if it began with `first` turns.
///
/// Makarov's chances are for a planet like Mercury, slowed by tides in rock. A rounder planet, as
/// heavier ones may be, is caught more easily. That they hold for every rocky planet and moon, and that none is
/// caught in faster resonances, are this crate's choices. So is that a caught body never gets free and that its orbit had
/// the same eccentricity then. Bodies of gas have no shape for the star to hold on to, and are never caught.
fn caught_turns_per_orbit(planet: &Planetesimal, first: f64, luck: f64) -> f64 {
    if planet.is_gas_giant {
        return 1.0;
    }
    // Slowing down, it comes to the fastest first. One number decides about all three.
    let mut past = 1.0;
    for (turns, chances) in CAUGHT {
        if first <= turns {
            continue;
        }
        let place = planet.e * 20.0;
        let at = |i: usize| chances.get(i).copied().unwrap_or(1.0);
        let below = place.floor();
        let chance =
            at(below as usize) + (at(below as usize + 1) - at(below as usize)) * (place - below);
        past *= 1.0 - chance;
        if luck >= past {
            return turns;
        }
    }
    1.0
}

/// Angle in degrees between a planet's equator and its orbit, from 0 to 180. Over 90 it turns backwards.
///
/// Large collisions late in formation leave every direction equally likely: Kokubo and Ida (2007), ApJ 671,
/// 2082, and Miguel and Brunini (2010), MNRAS 406, 1935, for planets of less than 10 Earths. For
/// giants it is an extrapolation. That tides which lock a planet, or hold it in a resonance, have also
/// set it upright is an assumption: it is so for Mercury and the Moon, nearly.
///
/// `luck` is a random number from 0 to 1.
pub fn axial_tilt(turning_is_set_by_tides: bool, luck: f64) -> f64 {
    if turning_is_set_by_tides {
        0.0
    } else {
        (2.0 * luck - 1.0).acos().to_degrees()
    }
}

/// This function implements the escape velocity calculation. Note that it appears that Fogg's eq.15 is i/ncorrect.
/// The mass is in units of solar mass, the radius in kilometers, and the velocity returned is in cm/sec.
pub fn escape_vel(mass: &f64, radius: &f64) -> f64 {
    let mass_in_grams = mass * SOLAR_MASS_IN_GRAMS;
    let radius_in_cm = radius * CM_PER_KM;
    (2.0 * GRAV_CONSTANT * mass_in_grams / radius_in_cm).sqrt()
}

/// This is Fogg's eq.16. The molecular weight (usually assumed to be N2) is used as the basis of the Root Mean Square velocity of the molecule or atom. The velocity returned is in cm/sec.
/// `orbital_radius` is where a planet of the Sun gets as much light, in AU.
pub fn rms_vel(molecular_weight: &f64, orbital_radius: &f64) -> f64 {
    let exospheric_temp = EARTH_EXOSPHERE_TEMP / orbital_radius.powf(2.0);
    ((3.0 * MOLAR_GAS_CONST * exospheric_temp) / molecular_weight).sqrt() * CM_PER_METER
}

/// This function returns the smallest molecular weight retained by the body, which is useful for determining the atmosphere composition. Orbital radius is in A.U.(ie: in units of the earth's orbital radius), mass is in units of solar masses, and equatorial radius is in units of kilometers.
pub fn molecule_limit(mass: &f64, equatorial_radius: &f64) -> f64 {
    let escape_velocity = escape_vel(mass, equatorial_radius);
    3.0 * (GAS_RETENTION_THRESHOLD * CM_PER_METER).powf(2.0)
        * MOLAR_GAS_CONST
        * EARTH_EXOSPHERE_TEMP
        / escape_velocity.powf(2.0)
}

/// This function calculates the surface acceleration of a planet. The mass is in units of solar masses, the radius in terms of km, and the acceleration is returned in units of cm/sec2.
pub fn acceleration(mass: &f64, radius: &f64) -> f64 {
    GRAV_CONSTANT * mass * SOLAR_MASS_IN_GRAMS / (radius * CM_PER_KM).powf(2.0)
}

/// This function calculates the surface gravity of a planet. The acceleration is in units of cm/sec2, and the gravity is returned in units of Earth gravities.
pub fn gravity(acceleration: &f64) -> f64 {
    acceleration / EARTH_ACCELERATION
}

/// This function returns the boiling point of water in an atmosphere of pressure 'surface_pressure_bar', given in bars. The boiling point is returned in units of Kelvin. This is Fogg's eq.21.
pub fn boiling_point_kelvin(surface_pressure_bar: &f64) -> f64 {
    // Above the critical pressure water no longer boils. Its critical point is at 220.6 bar and 647.1 K.
    if *surface_pressure_bar >= 220.6 {
        return 647.1;
    }
    1.0 / (surface_pressure_bar.ln() / -5050.5 + 1.0 / 373.0)
}

/// Given the surface temperature of a planet (in Kelvin), this function returns the fraction of the planet's surface covered by ice. This is Fogg's eq.24. See Hart in Icarus vol.33, p.28 for an explanation.
pub fn ice_fraction(hydrosphere_fraction: &f64, surface_temp_kelvin: &f64) -> f64 {
    let surface_temp_kelvin = match *surface_temp_kelvin > 328.0 {
        true => 328.0,
        false => *surface_temp_kelvin,
    };
    let mut temp = ((328.0 - surface_temp_kelvin) / 70.0).powf(5.0);

    if temp > 1.5 * hydrosphere_fraction {
        temp = 1.5 * hydrosphere_fraction;
    }

    if temp >= 1.0 {
        return 1.0;
    }

    temp
}

/// This is Fogg's eq.19. The ecosphere radius is given in AU, the orbital radius in AU, and the temperature returned is in Kelvin.
pub fn eff_temp(ecosphere_radius: &f64, orbital_radius: &f64, albedo: &f64) -> f64 {
    (ecosphere_radius / orbital_radius).sqrt()
        * ((1.0 - albedo) / 0.7).powf(0.25)
        * EARTH_EFFECTIVE_TEMP
}

/// Convert solar mass to Earth mass
pub fn get_earth_mass(mass: f64) -> f64 {
    mass * EARTH_MASSES_PER_SOLAR_MASS
}

/// Sets the temperature, albedo and ice of a rocky body without air, from the starlight it absorbs and radiates away again over its whole surface. The luminosity is in solar units, the distance from the star in AU. Draws no random numbers.
///
/// `sqrt(luminosity)` is where a body gets the sunlight Earth gets, which is what `eff_temp` was scaled to.
///
/// Bare rock at the inner edge of orbital zone 2 is about 137 K, cold enough for ice to last in a vacuum. Bodies from there outwards that formed with ice keep it on the surface; the rest are bare rock.
pub fn airless_surface_temp(planet: &mut Planetesimal, luminosity: &f64, star_distance: &f64) {
    let ice = planet.surface_ice();
    planet.hydrosphere = 0.0;
    planet.cloud_cover = 0.0;
    planet.ice_cover = ice;
    planet.albedo = AIRLESS_ROCKY_ALBEDO + (AIRLESS_ICE_ALBEDO - AIRLESS_ROCKY_ALBEDO) * ice;
    planet.surface_temp_kelvin = eff_temp(&luminosity.sqrt(), star_distance, &planet.albedo);
}

/// A body is tidally locked when it turns once per orbit. The day length is in hours, the orbital period in Earth days.
pub fn check_tidal_lock(day_length: f64, orbital_period: f64) -> bool {
    let year_in_hours = orbital_period * HOURS_PER_DAY;
    // As a ratio, zero and infinite periods compare as not locked.
    (day_length / year_in_hours - 1.0).abs() <= 1.0e-9
}

fn lim(x: f64) -> f64 {
    x / (1.0 + x.powf(4.0)).sqrt().sqrt()
}

fn soft(v: &f64, max: &f64, min: &f64) -> f64 {
    let dv = v - min;
    let dm = max - min;
    (lim(2.0 * dv / dm - 1.0) + 1.0) / 2.0 * dm + min
}

/// Sets the average day and night temperatures (StarGen's `high_temp` and `low_temp`), and the hottest and coldest of the year.
///
/// All four are StarGen's formulas, which name no source. The last two are not a model of seasons: they lie
/// farthest apart on a planet that stands upright, where a round orbit has no seasons, and closest on one
/// that lies on its side.
pub fn get_day_night_temp_kelvin(planet: &mut Planetesimal) {
    let Planetesimal {
        surface_pressure_bar,
        surface_temp_kelvin,
        axial_tilt,
        e,
        day_hours,
        ..
    } = planet;
    let pressmod: f64 = 1.0 / (1.0 + 20.0 * *surface_pressure_bar).sqrt();
    let ppmod = 1.0 / (10.0 + 5.0 * *surface_pressure_bar).sqrt();
    let tiltmod = ((*axial_tilt * PI / 180.0).cos() * (1.0 + *e).powf(2.0)).abs();
    let daymod = 1.0 / (200.0 / *day_hours + 1.0);
    let mh = (1.0 + daymod).powf(pressmod);
    let ml = (1.0 - daymod).powf(pressmod);
    let hi = mh * *surface_temp_kelvin;
    let mut lo = ml * *surface_temp_kelvin;
    let sh = hi + ((100.0 + hi) * tiltmod).powf(ppmod.sqrt());
    let wl = (lo - ((150.0 + lo) * tiltmod).powf(ppmod.sqrt())).max(0.0);
    let max = *surface_temp_kelvin + surface_temp_kelvin.sqrt() * 10.0;
    let min = *surface_temp_kelvin / (*day_hours + 24.0).sqrt();

    if lo < min {
        lo = min;
    }

    let high_temp = soft(&hi, &max, &min);
    let low_temp = soft(&lo, &max, &min);

    let max_temp = soft(&sh, &max, &min);
    let min_temp = soft(&wl, &max, &min);

    planet.day_temp_kelvin = high_temp;
    planet.night_temp_kelvin = low_temp;
    planet.max_temp_kelvin = max_temp;
    planet.min_temp_kelvin = min_temp;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::structs::primary_star::PrimaryStar;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    const SOLAR_SYSTEM_AGE: f64 = 4.6e9;

    /// A body with the given orbit (AU), mass (g), radius (km) and density (g/cc). `primary` is the mass it orbits, in solar masses.
    fn body(a: f64, e: f64, grams: f64, radius: f64, density: f64, primary: f64) -> Planetesimal {
        let mut planet = Planetesimal::new(&0.3, &50.0, &mut ChaCha8Rng::seed_from_u64(1));
        planet.a = a;
        planet.e = e;
        planet.mass = grams / SOLAR_MASS_IN_GRAMS;
        planet.radius = radius;
        planet.density = density;
        planet.orbital_period_days = period(&a, &planet.mass, &primary);
        planet
    }

    fn day_and_lock(planet: &mut Planetesimal, primary: f64) -> (f64, bool) {
        let day = day_length(planet, &primary, &SOLAR_SYSTEM_AGE, 0.5);
        (day, check_tidal_lock(day, planet.orbital_period_days))
    }

    #[test]
    fn earth_turns_in_about_16_hours() {
        // The model leaves out the Moon, which has slowed the real Earth to 24 hours.
        let mut earth = body(1.0, 0.0167, EARTH_MASS_IN_GRAMS, 6378.0, EARTH_DENSITY, 1.0);
        let (day, locked) = day_and_lock(&mut earth, 1.0);
        assert!((15.5..17.0).contains(&day), "{} hours", day);
        assert!(!locked);
        assert!(!earth.resonant_period);
    }

    #[test]
    fn jupiter_turns_in_under_10_hours() {
        let mut jupiter = body(5.2, 0.049, 1.898e30, 71492.0, 1.33, 1.0);
        jupiter.is_gas_giant = true;
        let (day, locked) = day_and_lock(&mut jupiter, 1.0);
        assert!((7.0..10.0).contains(&day), "{} hours", day);
        assert!(!locked);
    }

    #[test]
    fn mercury_is_in_a_spin_orbit_resonance() {
        // The real Mercury turns in 58.6 Earth days.
        let mut mercury = body(0.387, 0.2056, 3.301e26, 2440.0, 5.43, 1.0);
        let (day, locked) = day_and_lock(&mut mercury, 1.0);
        assert!(
            (58.5..58.8).contains(&(day / HOURS_PER_DAY)),
            "{} hours",
            day
        );
        assert!(mercury.resonant_period);
        assert!(!locked);
    }

    /// Share of rocky bodies slowed by tides that end with 1, 1.5, 2 and 2.5 turns per orbit.
    fn shares(e: f64) -> [f64; 4] {
        let mercury = body(0.387, e, 3.301e26, 2440.0, 5.43, 1.0);
        let mut counts = [0.0; 4];
        for i in 0..1000 {
            let luck = (f64::from(i) + 0.5) / 1000.0;
            let turns = caught_turns_per_orbit(&mercury, 100.0, luck);
            counts[(turns * 2.0) as usize - 2] += 0.001;
        }
        counts
    }

    #[test]
    fn more_are_caught_on_more_eccentric_orbits() {
        let near = |a: [f64; 4], b: [f64; 4]| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 0.01);
        assert!(near(shares(0.0), [1.0, 0.0, 0.0, 0.0]));
        assert!(near(shares(0.05), [0.88, 0.12, 0.0, 0.0]));
        assert!(near(shares(0.1), [0.61, 0.36, 0.03, 0.0]));
        // Makarov: a planet with Mercury's orbit never gets past 3:2, and is caught in 2:1 one time in four.
        let mercury = shares(0.2056);
        assert!(mercury[0] < 1.0e-9 && mercury[1] > 0.6, "{mercury:?}");
        assert!((0.23..0.32).contains(&mercury[2]), "{mercury:?}");
        // None is left for the slower ones.
        assert!(near(shares(0.5), [0.0, 0.0, 0.0, 1.0]));
        assert!(near(shares(0.95), [0.0, 0.0, 0.0, 1.0]));
    }

    /// Those that got past 5:2 and have not come to 2:1 yet still have a tilt of their own. One
    /// random number for both used to turn all of them backwards.
    #[test]
    fn bodies_that_got_past_a_resonance_are_tilted_either_way() {
        let star = PrimaryStar::observed(1.0, None, None, Some(3.889_768_93e8));
        let mut mercury = body(0.387, 0.35, 3.301e26, 2440.0, 5.43, 1.0);
        let (mut caught, mut upright, mut backwards) = (0, 0, 0);
        for seed in 0..1000 {
            let mut rng = ChaCha8Rng::seed_from_u64(seed);
            mercury.derive_planetary_environment(&star, &1.0, &mut rng);
            let turns = mercury.orbital_period_days * HOURS_PER_DAY / mercury.day_hours;
            if mercury.resonant_period {
                assert!((turns - 2.5).abs() < 1.0e-9 && mercury.axial_tilt == 0.0);
                caught += 1;
            } else {
                assert!((2.0..2.5).contains(&turns), "{turns}");
                if mercury.axial_tilt < 90.0 {
                    upright += 1;
                } else {
                    backwards += 1;
                }
            }
        }
        // Makarov's chance is 0.52.
        assert!((470..570).contains(&caught), "{caught}");
        let half = (1000 - caught) / 2;
        assert!((half - 45..half + 45).contains(&upright), "{upright}");
        assert!((half - 45..half + 45).contains(&backwards), "{backwards}");
    }

    #[test]
    fn a_body_is_caught_only_in_a_resonance_it_comes_to() {
        let mut mercury = body(0.387, 0.9, 3.301e26, 2440.0, 5.43, 1.0);
        let end = |planet: &Planetesimal, first| caught_turns_per_orbit(planet, first, 0.5);
        assert_eq!(
            [3.0, 2.2, 1.7, 1.2, 0.5].map(|f| end(&mercury, f)),
            [2.5, 2.0, 1.5, 1.0, 1.0]
        );
        mercury.is_gas_giant = true;
        assert_eq!(end(&mercury, 3.0), 1.0);
    }

    #[test]
    fn the_moon_is_locked_to_the_earth() {
        let earth = EARTH_MASS_IN_GRAMS / SOLAR_MASS_IN_GRAMS;
        let mut moon = body(0.00257, 0.055, 7.342e25, 1737.4, 3.34, earth);
        let (day, locked) = day_and_lock(&mut moon, earth);
        assert!(
            (27.0..28.0).contains(&(day / HOURS_PER_DAY)),
            "{} hours",
            day
        );
        assert!(locked);
    }

    /// A body so close that a year is shorter than the day it began with.
    #[test]
    fn tides_need_time_to_speed_a_body_up_too() {
        for e in [0.0, 0.2] {
            let mut earth = body(0.01, e, EARTH_MASS_IN_GRAMS, 6378.0, EARTH_DENSITY, 1.0);
            let year = earth.orbital_period_days * HOURS_PER_DAY;
            let mut after = |years: f64| {
                let day = day_length(&mut earth, &1.0, &years, 0.99);
                (day, earth.resonant_period)
            };
            let (first, _) = after(0.0);
            assert!((15.0..16.0).contains(&first) && first > year, "{first} h");
            let (soon, resonant) = after(1.0e-3);
            assert!(soon < first && soon > year && !resonant, "{soon} h");
            // It comes to one turn per orbit before any resonance.
            assert_eq!(after(1.0e9), (year, false));
        }
        // From the other side, at 0.1 AU.
        let mut earth = body(0.1, 0.0, EARTH_MASS_IN_GRAMS, 6378.0, EARTH_DENSITY, 1.0);
        let [first, soon, end] = [0.0, 1.0e4, 1.0e9].map(|y| day_length(&mut earth, &1.0, &y, 0.5));
        assert!(first < soon && soon < end, "{first} {soon} {end} h");
        assert!(check_tidal_lock(end, earth.orbital_period_days));
    }

    #[test]
    fn resonance_is_cleared_when_a_body_is_recalculated() {
        let mut planet = body(0.387, 0.2056, 3.301e26, 2440.0, 5.43, 1.0);
        day_and_lock(&mut planet, 1.0);
        assert!(planet.resonant_period);

        planet.e = 0.0;
        let (_, locked) = day_and_lock(&mut planet, 1.0);
        assert!(locked);
        assert!(!planet.resonant_period);
    }

    #[test]
    fn a_lock_ends_and_does_not_start_volcanoes_when_a_body_is_recalculated() {
        // Mercury's mass, moved from a close orbit to a wide one.
        let mut planet = body(0.2, 0.0, 3.301e26, 2440.0, 5.43, 1.0);
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let mut derive = |planet: &mut Planetesimal| {
            planet.derive_planetary_environment(&star_like_the_sun(1.0), &1.0, &mut rng);
            (planet.is_tidally_locked, planet.tectonic_activity)
        };
        assert_eq!(derive(&mut planet), (true, false));
        planet.a = 1.0;
        assert_eq!(derive(&mut planet), (false, false));
    }

    #[test]
    fn zero_and_infinite_periods_are_not_locked() {
        assert!(check_tidal_lock(24.0, 1.0));
        assert!(!check_tidal_lock(12.0, f64::INFINITY));
        assert!(!check_tidal_lock(f64::INFINITY, f64::INFINITY));
        assert!(!check_tidal_lock(f64::INFINITY, 1.0));
        assert!(!check_tidal_lock(0.0, 0.0));
    }

    #[test]
    fn planets_near_a_red_dwarf_are_locked_and_far_ones_are_not() {
        let mut accrete = crate::Accrete::new(1);
        accrete.stellar_mass = 0.1;
        accrete.planet_mass = 1.0 / EARTH_MASSES_PER_SOLAR_MASS;
        accrete.planet_e = 0.0;
        accrete.post_accretion_intensity = 0;
        // The habitable zone, and well outside it.
        for (distance, locked) in [(0.04, true), (0.5, false)] {
            accrete.planet_a = distance;
            let planet = accrete.planet();
            assert_eq!(planet.is_tidally_locked, locked, "{} h", planet.day_hours);
        }
    }

    /// The usual estimate of where dry planets lock: 0.024 (first day x age / Q)^(1/6) (star's mass)^(1/3) in cgs units, equation 1 of arXiv 2004.07134.
    #[test]
    fn an_earth_locks_where_others_find() {
        let age = SOLAR_SYSTEM_AGE * SECONDS_PER_YEAR;
        let usual = 0.024
            * (16.0 * SECONDS_PER_HOUR * age / 100.0).powf(1.0 / 6.0)
            * SOLAR_MASS_IN_GRAMS.cbrt()
            / CM_PER_AU;
        let locked = |distance: f64| {
            let mut earth = body(
                distance,
                0.0,
                EARTH_MASS_IN_GRAMS,
                6378.0,
                EARTH_DENSITY,
                1.0,
            );
            day_and_lock(&mut earth, 1.0).1
        };
        // About 0.42 AU for the Sun, and 0.51 here.
        assert!(locked(usual) && !locked(1.3 * usual), "{usual} AU");
    }

    #[test]
    fn day_and_night_differ_little_on_a_planet_that_turns_fast() {
        let mut planet = body(1.0, 0.0, EARTH_MASS_IN_GRAMS, 6378.0, EARTH_DENSITY, 1.0);
        planet.surface_temp_kelvin = 288.0;
        planet.surface_pressure_bar = 1.0;
        let mut day_and_night = |hours: f64| {
            planet.day_hours = hours;
            get_day_night_temp_kelvin(&mut planet);
            (planet.day_temp_kelvin, planet.night_temp_kelvin)
        };
        let (day, night) = day_and_night(24.0);
        assert!(day > 288.0 && night < 288.0, "{} / {} K", day, night);
        assert!(day - night < 30.0, "{} / {} K", day, night);

        let (slow_day, slow_night) = day_and_night(4000.0);
        assert!(slow_day > day && slow_night < night);
    }

    #[test]
    fn a_single_planet_has_a_finite_density() {
        let mut accrete = crate::Accrete::new(1);
        accrete.planet_mass = 1.0 / EARTH_MASSES_PER_SOLAR_MASS;
        accrete.planet_a = 1.0;
        accrete.planet_e = 0.0;
        let planet = accrete.planet();
        assert!(
            (3.0..8.0).contains(&planet.density),
            "{} g/cc",
            planet.density
        );
        assert!(planet.day_hours < planet.orbital_period_days * HOURS_PER_DAY);
    }

    /// A star of the Sun's mass, age and habitable zone, scaled to this luminosity.
    fn star_like_the_sun(luminosity: f64) -> PrimaryStar {
        let mut star = PrimaryStar::observed(1.0, Some(luminosity), None, None);
        star.ecosphere = (0.8 * luminosity.sqrt(), 1.7 * luminosity.sqrt());
        star
    }

    /// The body's environment around a star of this luminosity, whose mass is taken as 1.
    fn settle(planet: &mut Planetesimal, luminosity: f64) {
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        planet.derive_planetary_environment(&star_like_the_sun(luminosity), &1.0, &mut rng);
    }

    #[test]
    fn bodies_without_air_are_as_warm_as_the_real_ones() {
        // Measured averages: Mercury about 440 K, the Moon about 270 K (it varies with how it is averaged), Ganymede 110 K.
        for (name, a, grams, range, ice) in [
            ("Mercury", 0.387, 3.301e26, 430.0..450.0, 0.0),
            ("Moon", 1.0, 7.342e25, 265.0..280.0, 0.0),
            ("Ganymede", 5.2, 1.482e26, 95.0..115.0, 1.0),
        ] {
            let mut planet = body(a, 0.0, grams, 2000.0, 3.0, 1.0);
            planet.is_moon = name != "Mercury";
            planet.ice_share = if ice > 0.0 { 0.5 } else { 0.0 };
            if planet.is_moon {
                planet.a = 0.005;
            }
            planet.distance_to_primary_star = a;
            settle(&mut planet, 1.0);
            assert_eq!(planet.surface_pressure_bar, 0.0, "{}", name);
            let temp = planet.surface_temp_kelvin;
            assert!(range.contains(&temp), "{}: {} K", name, temp);
            assert_eq!(planet.ice_cover, ice, "{}", name);
            assert!(
                planet.day_temp_kelvin > temp && planet.night_temp_kelvin < temp,
                "{}",
                name
            );
            assert!(planet.night_temp_kelvin > 0.0, "{}", name);
        }
    }

    #[test]
    fn equal_sunlight_gives_equal_temperature_around_any_star() {
        for relative in [0.3, 1.0, 3.9, 4.1, 30.0] {
            let temps = [1.0e-3_f64, 0.05, 1.0, 40.0, 1.0e4].map(|luminosity| {
                let mut planet = body(1.0, 0.0, 7.342e25, 1737.0, 3.3, 1.0);
                let distance = relative * luminosity.sqrt();
                planet.ice_share = 0.5;
                planet.orbit_zone = orbital_zone(&luminosity, distance);
                airless_surface_temp(&mut planet, &luminosity, &distance);
                planet.surface_temp_kelvin
            });
            for temp in temps {
                assert!((temp / temps[0] - 1.0).abs() < 1.0e-9, "{:?}", temps);
            }
        }
    }

    #[test]
    fn a_body_that_loses_its_air_loses_its_sea_and_clouds() {
        let mut planet = body(0.387, 0.0, 3.301e26, 2440.0, 5.43, 1.0);
        planet.hydrosphere = 0.7;
        planet.cloud_cover = 0.5;
        settle(&mut planet, 1.0);
        assert_eq!((planet.hydrosphere, planet.cloud_cover), (0.0, 0.0));
    }

    #[test]
    fn a_gas_giant_has_the_temperature_of_its_clouds() {
        // The real Jupiter has 124 K, of which sunlight alone would give 103 K.
        let mut jupiter = body(5.2, 0.049, 1.898e30, 71492.0, 1.33, 1.0);
        jupiter.is_gas_giant = true;
        settle(&mut jupiter, 1.0);
        for temp in [
            jupiter.surface_temp_kelvin,
            jupiter.day_temp_kelvin,
            jupiter.night_temp_kelvin,
        ] {
            assert!((115.0..135.0).contains(&temp), "{} K", temp);
        }
    }

    #[test]
    fn generated_bodies_have_real_temperatures_around_any_star() {
        let (mut giants, mut airy) = (0, 0);
        for mass in [
            0.1, 0.2, 0.4, 0.8, 1.0, 1.3, 1.6, 1.8, 2.1, 5.0, 18.0, 40.0, 60.0,
        ] {
            for seed in 0..12 {
                let mut accrete = crate::Accrete::new(seed);
                accrete.stellar_mass = mass;
                let system = accrete.planetary_system();
                let earth_light = system.primary_star.stellar_luminosity.sqrt();
                for planet in &system.planets {
                    // What a black body at the planet's distance would have.
                    let black = eff_temp(&earth_light, &planet.a, &0.0);
                    for b in std::iter::once(planet).chain(&planet.moons) {
                        giants += usize::from(b.is_gas_giant);
                        airy += usize::from(!b.is_gas_giant && b.surface_pressure_bar > 0.0);
                        for temp in [
                            b.surface_temp_kelvin,
                            b.day_temp_kelvin,
                            b.night_temp_kelvin,
                        ] {
                            assert!(
                                temp > 0.0 && temp < 4.0 * black,
                                "star {}: {} K, black body {} K",
                                mass,
                                temp,
                                black
                            );
                        }
                        for size in [
                            b.radius,
                            b.density,
                            b.day_hours,
                            b.escape_velocity,
                            b.surface_accel,
                        ] {
                            assert!(size > 0.0 && size.is_finite(), "star {}: {:?}", mass, b);
                        }
                        // Heavier bodies than 13 Jupiters are brown dwarfs, or stars, not planets.
                        if b.is_gas_giant && b.earth_masses < 4000.0 {
                            assert!((0.2..30.0).contains(&b.density), "star {mass}: {b:?}");
                        }
                        assert!(
                            b.surface_pressure_bar >= 0.0,
                            "star {}: {} bar",
                            mass,
                            b.surface_pressure_bar
                        );
                    }
                }
            }
        }
        assert!(
            giants > 100 && airy > 100,
            "{} giants, {} with air",
            giants,
            airy
        );
    }

    #[test]
    fn half_of_all_planets_are_tilted_by_more_than_60_degrees_either_way() {
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let tilts: Vec<f64> = (0..4000)
            .map(|_| axial_tilt(false, rng.gen_range(0.0..1.0)))
            .collect();
        assert!(tilts.iter().all(|t| (0.0..=180.0).contains(t)));
        let count = |from: f64, to: f64| tilts.iter().filter(|t| (from..to).contains(t)).count();
        assert!((1900..2100).contains(&count(60.0, 120.0)));
        assert!((1900..2100).contains(&count(90.0, 181.0)));
        assert_eq!(axial_tilt(true, 0.9), 0.0);
    }
}
