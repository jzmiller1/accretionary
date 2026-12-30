use rand::RngCore;

use crate::consts::*;
use crate::structs::planetesimal::*;
use crate::utils::*;

/// This function, given the orbital radius of a planet in AU, returns the orbital 'zone' of the particle.
pub fn orbital_zone(luminosity: &f64, distance_to_primary_star: f64) -> i32 {
    if distance_to_primary_star < (4.0 * luminosity.sqrt()) {
        return 1;
    } else if distance_to_primary_star < (15.0 * luminosity.sqrt()) {
        return 2;
    }
    3
}

/// The mass is in units of solar masses, and the density is in units of grams/cc. The radius returned is in units of km.
pub fn volume_radius(mass: &f64, density: &f64) -> f64 {
    let volume = mass * SOLAR_MASS_IN_GRAMS / density;
    ((3.0 * volume) / (4.0 * PI)).powf(0.33) / CM_PER_KM
}

/// Returns the radius of the planet in kilometers.
/// The mass passed in is in units of solar masses, the orbital radius in A.U.
/// This formula is listed as eq.9 in Fogg's article, although some typos crop up in that eq. See "The Internal Constitution of Planets", by Dr. D. S. Kothari, Mon. Not. of the Royal Astronomical Society, vol 96 pp.833-843, 1936 for the derivation. Specifically, this is Kothari's eq.23, which appears on page 840.
pub fn kothari_radius(mass: &f64, giant: &bool, zone: &i32) -> f64 {
    let mut atomic_weight = 0.0;
    let mut atomic_num = 0.0;

    match (zone, giant) {
        (1, true) => {
            atomic_weight = 9.5;
            atomic_num = 4.5;
        }
        (1, false) => {
            atomic_weight = 15.0;
            atomic_num = 8.0;
        }
        (2, true) => {
            atomic_weight = 2.47;
            atomic_num = 2.0;
        }
        (2, false) => {
            atomic_weight = 10.0;
            atomic_num = 5.0;
        }
        (3, true) => {
            atomic_weight = 7.0;
            atomic_num = 4.0;
        }
        (3, false) => {
            atomic_weight = 10.0;
            atomic_num = 5.0;
        }
        (_, _) => (),
    }

    let mut temp: f64 = atomic_weight * atomic_num;
    temp = 2.0 * BETA_20 * SOLAR_MASS_IN_GRAMS.powf(1.0 / 3.0) / (A1_20 * temp.powf(1.0 / 3.0));

    let mut temp2 = A2_20 * atomic_weight.powf(4.0 / 3.0) * SOLAR_MASS_IN_GRAMS.powf(2.0 / 3.0);
    temp2 *= mass.powf(2.0 / 3.0);
    temp2 /= A1_20 * atomic_num.powf(2.0);
    temp2 += 1.0;

    temp /= temp2;
    temp = (temp * mass.powf(1.0 / 3.0)) / CM_PER_KM;
    temp /= JIMS_FUDGE;

    temp
}

/// The mass passed in is in units of solar masses, and the orbital radius is in units of AU. The density is returned in units of grams/cc.
pub fn empirical_density(
    mass: &f64,
    distance_to_primary_star: &f64,
    ecosphere_radius: &f64,
    is_gas_giant: &bool,
) -> f64 {
    let mut density = (mass * EARTH_MASSES_PER_SOLAR_MASS).powf(1.0 / 8.0);
    density *= (ecosphere_radius / distance_to_primary_star).powf(0.25);

    match is_gas_giant {
        true => density * 1.2,
        false => density * 5.5,
    }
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

/// Fogg's information for this routine came from Dole "Habitable Planets for Man", Blaisdell Publishing Company, NY, 1964. From this, he came up with his eq.12, which is the equation for the base_angular_velocity below.
/// Going a bit further, he found an equation for the change in angular velocity per time (dw/dt) from P. Goldreich and S. Soter's paper "Q in the Solar System" in Icarus, vol 5, pp.375-389 (1966).
/// Comparing to the change in angular velocity for the Earth, we can come up with an approximation for our new planet (his eq.13) and take that into account.
/// The age of the system is in years. Returns the day length in hours and sets `resonant_period`.
pub fn day_length(planet: &mut Planetesimal, stellar_mass: &f64, age: &f64) -> f64 {
    planet.resonant_period = false;
    let planet_mass_in_grams = planet.mass * SOLAR_MASS_IN_GRAMS;
    let equatorial_radius_in_cm = planet.radius * CM_PER_KM;
    let year_in_hours = planet.orbital_period_days * HOURS_PER_DAY;

    let k2 = match planet.is_gas_giant {
        true => 0.24,
        false => 0.33,
    };

    let base_angular_velocity =
        (2.0 * J * planet_mass_in_grams / (k2 * equatorial_radius_in_cm.powf(2.0))).sqrt();

    let change_in_angular_velocity = CHANGE_IN_EARTH_ANG_VEL
        * (planet.density / EARTH_DENSITY)
        * (equatorial_radius_in_cm / EARTH_RADIUS_IN_CM)
        * (EARTH_MASS_IN_GRAMS / planet_mass_in_grams)
        * stellar_mass.powf(2.0)
        * (1.0 / planet.a.powf(6.0));

    let ang_velocity = base_angular_velocity + (change_in_angular_velocity * age);

    let (stopped, day_in_hours) = match ang_velocity <= 0.0 {
        true => (true, INCREDIBLY_LARGE_NUMBER),
        false => (
            false,
            RADIANS_PER_ROTATION / (SECONDS_PER_HOUR * ang_velocity),
        ),
    };

    if day_in_hours >= year_in_hours || stopped {
        if planet.e > 0.1 {
            let spin_resonance_factor = (1.0 - planet.e) / (1.0 + planet.e);
            planet.resonant_period = true;
            return spin_resonance_factor * year_in_hours;
        } else {
            return year_in_hours;
        }
    }
    day_in_hours
}

/// The orbital radius is expected in units of Astronomical Units (AU).
/// Inclination is returned in units of degrees.
pub fn inclination(orbital_radius: &f64, rng: &mut dyn RngCore) -> f64 {
    let inclination = orbital_radius.powf(0.2) * about(EARTH_AXIAL_TILT, 0.4, rng);
    inclination % 360.0
}

/// This function implements the escape velocity calculation. Note that it appears that Fogg's eq.15 is i/ncorrect.
/// The mass is in units of solar mass, the radius in kilometers, and the velocity returned is in cm/sec.
pub fn escape_vel(mass: &f64, radius: &f64) -> f64 {
    let mass_in_grams = mass * SOLAR_MASS_IN_GRAMS;
    let radius_in_cm = radius * CM_PER_KM;
    (2.0 * GRAV_CONSTANT * mass_in_grams / radius_in_cm).sqrt()
}

/// This is Fogg's eq.16. The molecular weight (usually assumed to be N2) is used as the basis of the Root Mean Square velocity of the molecule or atom. The velocity returned is in cm/sec.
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

/// Note that if the orbital radius of the planet is greater than or equal to R_inner, 99% of it's volatiles are assumed to have been deposited in surface reservoirs (otherwise, it suffers from the greenhouse effect).
pub fn greenhouse(
    distance_to_primary_star: &f64,
    orbit_zone: &i32,
    surface_pressure_bar: &f64,
    ecosphere_radius: &f64,
) -> bool {
    let greenhouse_radius = ecosphere_radius * GREENHOUSE_EFFECT_CONST;
    *distance_to_primary_star < greenhouse_radius && *orbit_zone == 1 && *surface_pressure_bar > 0.0
}

/// This implements Fogg's eq.17. The 'inventory' returned is unitless.
pub fn vol_inventory(
    mass: &f64,
    escape_vel: &f64,
    rms_vel: &f64,
    stellar_mass: &f64,
    zone: &i32,
    greenhouse_effect: &bool,
    rng: &mut dyn RngCore,
) -> f64 {
    let velocity_ratio = escape_vel / rms_vel;

    if velocity_ratio < GAS_RETENTION_THRESHOLD {
        return 0.0;
    }

    let proportion_const = match zone {
        1 => 100000.0,
        2 => 75000.0,
        3 => 250.0,
        _ => 10.0,
    };

    let mass_in_earth_units = mass * EARTH_MASSES_PER_SOLAR_MASS;
    let temp1 = proportion_const * mass_in_earth_units / stellar_mass;
    // The flat variation can take a small inventory below zero, which leaves no gas.
    let temp2 = about(temp1, 0.2, rng).max(0.0);

    if *greenhouse_effect {
        return temp2;
    }

    temp2 / 100.0
}

/// This implements Fogg's eq.18. The pressure returned is in units of bars. The gravity is in units of Earth gravities, the radius in units of kilometers.
pub fn pressure(volatile_gas_inventory: &f64, equatorial_radius: &f64, gravity: &f64) -> f64 {
    let equatorial_radius = EARTH_RADIUS_IN_KM / equatorial_radius;
    (volatile_gas_inventory * gravity / equatorial_radius.powf(2.0)) / EARTH_SURF_PRES_IN_MILLIBARS
}

/// This function returns the boiling point of water in an atmosphere of pressure 'surface_pressure_bar', given in bars. The boiling point is returned in units of Kelvin. This is Fogg's eq.21.
pub fn boiling_point_kelvin(surface_pressure_bar: &f64) -> f64 {
    1.0 / (surface_pressure_bar.log(std::f64::consts::E) / -5050.5 + 1.0 / 373.0)
}

/// This function is Fogg's eq.22. Given the volatile gas inventory and planetary radius of a planet (in Km), this function returns the fraction of the planet covered with water.
pub fn hydrosphere_fraction(volatile_gas_inventory: &f64, planetary_radius: &f64) -> f64 {
    let hydrosphere_fraction =
        0.75 * volatile_gas_inventory / 1000.0 * (EARTH_RADIUS_IN_KM / planetary_radius).powf(2.0);

    match hydrosphere_fraction >= 1.0 {
        true => 1.0,
        false => hydrosphere_fraction,
    }
}

/// Given the surface temperature of a planet (in Kelvin), this function  returns the fraction of cloud cover available. This is Fogg's eq.23.
/// See Hart in "Icarus" (vol 33, pp23 - 39, 1978) for an explanation.
/// This equation is Hart's eq.3.
/// It was modified slightly by using constants and relationships from
/// Glass's book "Introduction to Planetary Geology", p.46.
/// The 'CLOUD_COVERAGE_FACTOR' is the amount of surface area on Earth covered by one Kg. of cloud.
pub fn cloud_fraction(
    surface_temp_kelvin: f64,
    smallest_mw_retained: f64,
    equatorial_radius: f64,
    hydrosphere_fraction: f64,
) -> f64 {
    if smallest_mw_retained > WATER_VAPOR {
        return 0.0;
    }

    let surface_area = 4.0 * PI * equatorial_radius.powf(2.0);
    let hydrosphere_mass = hydrosphere_fraction * surface_area * EARTH_WATER_MASS_PER_AREA;
    let water_vapor_in_kg =
        (0.00000001 * hydrosphere_mass) * (Q2_36 * (surface_temp_kelvin - 288.0)).exp();
    let mut fraction = CLOUD_COVERAGE_FACTOR * water_vapor_in_kg / surface_area;

    if fraction >= 1.0 {
        fraction = 1.0;
    }

    fraction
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

/// This is Fogg's eq.20, and is also Hart's eq.20 in his "Evolution of Earth's Atmosphere" article. The effective temperature given is in units of Kelvin, as is the rise in temperature produced by the greenhouse effect, which is returned.
pub fn green_rise(optical_depth: f64, effective_temp: f64, surface_pressure_bar: f64) -> f64 {
    let convection_factor = EARTH_CONVECTION_FACTOR * surface_pressure_bar.powf(0.25);
    ((1.0 + 0.75 * optical_depth).powf(0.25) - 1.0) * effective_temp * convection_factor
}

/// The surface temperature passed in is in units of Kelvin.
/// The cloud adjustment is the fraction of cloud cover obscuring each of the three major components of albedo that lie below the clouds.
pub fn planet_albedo(
    water_fraction: &f64,
    cloud_fraction: &f64,
    ice_fraction: &f64,
    surface_pressure_bar: &f64,
    rng: &mut dyn RngCore,
) -> f64 {
    let mut rock_fraction = 1.0 - *water_fraction - *ice_fraction;
    let mut components: f64 = 0.0;

    if *water_fraction > 0.0 {
        components += 1.0;
    }
    if *ice_fraction > 0.0 {
        components += 1.0;
    }
    if rock_fraction > 0.0 {
        components += 1.0;
    }

    let cloud_adjustment = *cloud_fraction / components;

    if rock_fraction >= cloud_adjustment {
        rock_fraction -= cloud_adjustment;
    } else {
        rock_fraction = 0.0;
    }

    let water_fraction = match *water_fraction > cloud_adjustment {
        true => *water_fraction - cloud_adjustment,
        false => 0.0,
    };

    let ice_fraction = match *ice_fraction > cloud_adjustment {
        true => *ice_fraction - cloud_adjustment,
        false => 0.0,
    };

    let cloud_contribution = *cloud_fraction * about(CLOUD_ALBEDO, 0.2, rng);
    let water_contribution = water_fraction * about(WATER_ALBEDO, 0.2, rng);
    let (rock_contribution, ice_contribution) = match *surface_pressure_bar == 0.0 {
        true => (
            rock_fraction * about(AIRLESS_ROCKY_ALBEDO, 0.3, rng),
            ice_fraction * about(AIRLESS_ICE_ALBEDO, 0.4, rng),
        ),
        false => (
            rock_fraction * about(ROCKY_ALBEDO, 0.1, rng),
            ice_fraction * about(ICE_ALBEDO, 0.1, rng),
        ),
    };

    cloud_contribution + rock_contribution + water_contribution + ice_contribution
}

/// This function returns the dimensionless quantity of optical depth, which is useful in determining the amount of greenhouse effect on a planet.
pub fn opacity(molecular_weight: f64, surface_pressure_bar: f64) -> f64 {
    let mut optical_depth = 0.0;

    if (0.0..10.0).contains(&molecular_weight) {
        optical_depth += 3.0;
    }
    if (10.0..20.0).contains(&molecular_weight) {
        optical_depth += 2.34;
    }
    if (20.0..30.0).contains(&molecular_weight) {
        optical_depth += 1.0;
    }
    if (30.0..45.0).contains(&molecular_weight) {
        optical_depth += 0.15;
    }
    if (45.0..100.0).contains(&molecular_weight) {
        optical_depth += 0.05;
    }

    if surface_pressure_bar >= 0.07 {
        optical_depth *= 8.333;
    } else if surface_pressure_bar >= 0.05 {
        optical_depth *= 6.666;
    } else if surface_pressure_bar >= 0.03 {
        optical_depth *= 3.333;
    } else if surface_pressure_bar >= 0.01 {
        optical_depth *= 2.0;
    } else if surface_pressure_bar >= 0.005 {
        optical_depth *= 1.5;
    }

    optical_depth
}

/// Convert solar mass to Earth mass
pub fn get_earth_mass(mass: f64) -> f64 {
    mass * EARTH_MASSES_PER_SOLAR_MASS
}

/// The temperature calculated is in degrees Kelvin.
pub fn iterate_surface_temp(
    planet: &mut Planetesimal,
    ecosphere_radius: &f64,
    rng: &mut dyn RngCore,
) -> f64 {
    let mut albedo = 0.0;
    let mut water = 0.0;
    let mut clouds = 0.0;
    let mut ice = 0.0;

    let mut optical_depth = opacity(planet.molecule_weight, planet.surface_pressure_bar);
    let mut effective_temp = eff_temp(ecosphere_radius, &planet.a, &EARTH_ALBEDO);
    let mut greenhouse_rise =
        green_rise(optical_depth, effective_temp, planet.surface_pressure_bar);
    let mut surface_temp_kelvin = effective_temp + greenhouse_rise;
    let mut previous_temp = surface_temp_kelvin - 5.0;

    while (surface_temp_kelvin - previous_temp).abs() > 1.0 {
        previous_temp = surface_temp_kelvin;
        water = hydrosphere_fraction(&planet.volatile_gas_inventory, &planet.radius);
        clouds = cloud_fraction(
            surface_temp_kelvin,
            planet.molecule_weight,
            planet.radius,
            water,
        );
        ice = ice_fraction(&water, &surface_temp_kelvin);

        if surface_temp_kelvin >= planet.boiling_point_kelvin
            || surface_temp_kelvin <= FREEZING_POINT_OF_WATER
        {
            water = 0.0;
        }
        albedo = planet_albedo(&water, &clouds, &ice, &planet.surface_pressure_bar, rng);
        optical_depth = opacity(planet.molecule_weight, planet.surface_pressure_bar);
        effective_temp = eff_temp(ecosphere_radius, &planet.a, &albedo);
        greenhouse_rise = green_rise(optical_depth, effective_temp, planet.surface_pressure_bar);
        surface_temp_kelvin = effective_temp + greenhouse_rise;
    }
    planet.hydrosphere = water;
    planet.cloud_cover = clouds;
    planet.ice_cover = ice;
    planet.albedo = albedo;
    planet.surface_temp_kelvin = surface_temp_kelvin;
    surface_temp_kelvin
}

/// Sets the temperature, albedo and ice of a rocky body without air, from the starlight it absorbs and radiates away again over its whole surface. The luminosity is in solar units, the distance from the star in AU. Draws no random numbers.
///
/// `sqrt(luminosity)` is where a body gets the sunlight Earth gets, which is what `eff_temp` was scaled to, so this holds for any star. The habitable zone's outer edge, used for bodies with air, is further out and gives too much heat.
///
/// Bare rock at the inner edge of orbital zone 2 is about 137 K, cold enough for ice to last in a vacuum. Bodies from there outwards formed with ice (see `kothari_radius`) and keep it on the surface; nearer ones are bare rock. The zone is taken from the distance to the star because a moon's own `orbit_zone` is only a placeholder.
pub fn airless_surface_temp(planet: &mut Planetesimal, luminosity: &f64, star_distance: &f64) {
    let icy = orbital_zone(luminosity, *star_distance) > 1;
    planet.hydrosphere = 0.0;
    planet.cloud_cover = 0.0;
    planet.ice_cover = if icy { 1.0 } else { 0.0 };
    planet.albedo = if icy {
        AIRLESS_ICE_ALBEDO
    } else {
        AIRLESS_ROCKY_ALBEDO
    };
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
    use rand::SeedableRng;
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
        let day = day_length(planet, &primary, &SOLAR_SYSTEM_AGE);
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
            (57.0..60.0).contains(&(day / HOURS_PER_DAY)),
            "{} hours",
            day
        );
        assert!(mercury.resonant_period);
        assert!(!locked);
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
    fn geology_follows_the_lock_when_a_body_is_recalculated() {
        // Mercury's mass, too small for an atmosphere, moved from a close orbit to a wide one.
        let mut planet = body(0.2, 0.0, 3.301e26, 2440.0, 5.43, 1.0);
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let mut derive = |planet: &mut Planetesimal| {
            planet.derive_planetary_environment(&star_like_the_sun(1.0), &1.0, &mut rng);
            (
                planet.is_tidally_locked,
                planet.tectonic_activity,
                planet.magnetosphere,
            )
        };
        assert_eq!(derive(&mut planet), (true, true, true));
        planet.a = 1.0;
        assert_eq!(derive(&mut planet), (false, false, false));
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
    fn a_red_dwarf_does_not_slow_planets_for_its_whole_lifetime() {
        // The star lives for about 3 trillion years. Over that time this planet would stop turning.
        let mut accrete = crate::Accrete::new(1);
        accrete.stellar_mass = 0.1;
        accrete.planet_mass = 1.0 / EARTH_MASSES_PER_SOLAR_MASS;
        accrete.planet_a = 0.3;
        accrete.planet_e = 0.0;
        let planet = accrete.planet();
        assert!(!planet.is_tidally_locked, "{} hours", planet.day_hours);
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
            planet.orbit_zone = 3;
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
                airless_surface_temp(&mut planet, &luminosity, &(relative * luminosity.sqrt()));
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
        // Sunlight alone gives the real Jupiter about 110 K.
        let mut jupiter = body(5.2, 0.049, 1.898e30, 71492.0, 1.33, 1.0);
        jupiter.is_gas_giant = true;
        settle(&mut jupiter, 1.0);
        for temp in [
            jupiter.surface_temp_kelvin,
            jupiter.day_temp_kelvin,
            jupiter.night_temp_kelvin,
        ] {
            assert!((90.0..120.0).contains(&temp), "{} K", temp);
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
                        let hot = b.is_gas_giant && planet.a < 0.1 * earth_light;
                        giants += usize::from(b.is_gas_giant);
                        airy += usize::from(!b.is_gas_giant && b.surface_pressure_bar > 0.0);
                        for temp in [
                            b.surface_temp_kelvin,
                            b.day_temp_kelvin,
                            b.night_temp_kelvin,
                        ] {
                            assert!(
                                temp > 0.0 && temp < 3.0 * black,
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
                        // The density formula makes giants very close to a bright star too dense.
                        if b.is_gas_giant && !hot {
                            assert!(
                                (0.2..10.0).contains(&b.density),
                                "star {}: {} g/cc",
                                mass,
                                b.density
                            );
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
    fn a_tiny_gas_inventory_is_never_negative() {
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let mass = 0.007 / EARTH_MASSES_PER_SOLAR_MASS;
        for _ in 0..200 {
            let gas = vol_inventory(&mass, &10.0, &1.0, &60.0, &3, &false, &mut rng);
            assert!(gas >= 0.0, "{}", gas);
        }
    }
}
