use crate::consts::*;
use crate::enviro::*;
use crate::events_log::accrete_event::AccreteEvents;
use crate::structs::*;
use crate::utils::*;

use rand::distributions::Alphanumeric;
use rand::{Rng, RngCore, SeedableRng};
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

// http://orbitsimulator.com/formulas/
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Planetesimal {
    // "In an anonymous footnote to his 1766 translation of Charles Bonnet's Contemplation de la Nature, the astronomer Johann Daniel Titius of Wittenberg noted an apparent pattern in the layout of the planets, now known as the Titius-Bode Law. If one began a numerical sequence at 0, then included 3, 6, 12, 24, 48, etc., doubling each time, and added four to each number and divided by 10, this produced a remarkably close approximation to the radii of the orbits of the known planets as measured in astronomic units."
    // Semi-major axis, AU
    pub a: f64,
    // Semi-minor axis, AU
    pub b: f64,
    // eccentricity of the orbit, unitless
    pub e: f64,
    pub distance_to_primary_star: f64,
    pub mass: f64,
    pub earth_masses: f64,
    pub is_gas_giant: bool,
    /// Dole's zone of the orbit, in the light the star has now.
    pub orbit_zone: i32,
    /// Share of ice, by mass, in what the body formed from. A star that brightens later does not change
    /// it: no ice is taken away, not even from bodies now too warm to keep it on the surface.
    pub ice_share: f64,
    /// Nitrogen that came with the ice, for the body's mass, where Titan is 1: see
    /// `climate::nitrogen_from_ice`. Like the ice, it stays the same wherever the body goes.
    pub nitrogen_share: f64,
    // equatorial radius, km
    pub radius: f64,
    pub earth_radii: f64,
    // density, g/cc
    pub density: f64,
    /// Tides ended with the body turning 1.5, 2 or 2.5 times per orbit, as Mercury does 1.5 times.
    pub resonant_period: bool,
    // units of degrees
    pub axial_tilt: f64,
    // units of cm/sec
    pub escape_velocity: f64,
    // units of cm/sec2
    pub surface_accel: f64,
    // units of Earth gravities
    pub surface_grav: f64,
    // units of cm/sec
    pub rms_velocity: f64,
    pub escape_velocity_km_per_sec: f64,
    pub orbital_period_days: f64,
    pub day_hours: f64,
    pub length_of_year: f64,
    pub molecule_weight: f64,
    /// Gas for the body's mass, where Earth has about 1000.
    pub volatile_gas_inventory: f64,
    /// Too much starlight for oceans, as on Venus.
    pub greenhouse_effect: bool,
    pub albedo: f64,
    pub is_tidally_locked: bool,
    pub surface_pressure_bar: f64,
    pub surface_temp_kelvin: f64,
    pub day_temp_kelvin: f64,
    pub night_temp_kelvin: f64,
    /// Hottest and coldest of the year. Without air this is of day and night near the equator, and tilt has no part in it.
    pub max_temp_kelvin: f64,
    pub min_temp_kelvin: f64,
    pub boiling_point_kelvin: f64,
    pub hydrosphere: f64,
    pub cloud_cover: f64,
    pub ice_cover: f64,
    pub moons: Vec<Planetesimal>,
    pub rings: Vec<Ring>,
    pub is_moon: bool,
    // orbit clearing less than 1.0 is threshold between planet and dearf planet
    pub orbit_clearing: f64,
    // dwarf planet may have an astroid field or other objects on its orbit
    pub is_dwarf_planet: bool,
    pub hill_sphere: f64,
    /// Volcanoes are taken to be still at work, by a model of the heat inside: see `interior::volcanic_activity`. It is no
    /// amount of gas, and says nothing about moving plates.
    pub volcanic_activity: bool,
    pub magnetosphere: bool,
    // if planet had collision with other objects
    pub has_collision: bool,
    pub id: String,
}

impl Planetesimal {
    pub fn new(
        planetesimal_inner_bound: &f64,
        planetesimal_outer_bound: &f64,
        rng: &mut dyn RngCore,
    ) -> Self {
        let a = rng.gen_range(*planetesimal_inner_bound..*planetesimal_outer_bound);
        let e = random_eccentricity(rng);
        let b = semi_minor_axis(a, e);
        let id = random_id(rng);

        Planetesimal {
            a,
            b,
            e,
            distance_to_primary_star: a,
            mass: PROTOPLANET_MASS,
            earth_masses: 0.0,
            orbit_zone: 0,
            ice_share: 0.0,
            nitrogen_share: 0.0,
            radius: 0.0,
            earth_radii: 0.0,
            density: 0.0,
            orbital_period_days: 0.0,
            day_hours: 0.0,
            resonant_period: false,
            axial_tilt: 0.0,
            escape_velocity: 0.0,
            surface_accel: 0.0,
            surface_grav: 0.0,
            rms_velocity: 0.0,
            molecule_weight: 0.0,
            volatile_gas_inventory: 0.0,
            greenhouse_effect: false,
            albedo: 0.0,
            surface_temp_kelvin: 0.0,
            day_temp_kelvin: 0.0,
            night_temp_kelvin: 0.0,
            max_temp_kelvin: 0.0,
            min_temp_kelvin: 0.0,
            surface_pressure_bar: 0.0,
            boiling_point_kelvin: 0.0,
            hydrosphere: 0.0,
            cloud_cover: 0.0,
            ice_cover: 0.0,
            moons: Vec::new(),
            rings: Vec::new(),
            length_of_year: 0.0,
            escape_velocity_km_per_sec: 0.0,
            is_tidally_locked: false,
            is_moon: false,
            is_gas_giant: false,
            is_dwarf_planet: false,
            orbit_clearing: 0.0,
            hill_sphere: 0.0,
            volcanic_activity: false,
            magnetosphere: false,
            has_collision: false,
            id,
        }
    }

    /// Zero-initialized stub for `std::mem::replace` extraction. Used by
    /// `planetesimals_intersect` to take owned `Planetesimal` values out of
    /// `&mut Planetesimal` slots before calling `capture_moon`. The slot is
    /// overwritten in the same statement, so this value is never observed.
    /// Visibility is `pub(crate)` to keep it out of the public API.
    pub(crate) fn placeholder() -> Self {
        Planetesimal {
            a: 0.0,
            b: 0.0,
            e: 0.0,
            distance_to_primary_star: 0.0,
            mass: 0.0,
            earth_masses: 0.0,
            orbit_zone: 0,
            ice_share: 0.0,
            nitrogen_share: 0.0,
            radius: 0.0,
            earth_radii: 0.0,
            density: 0.0,
            orbital_period_days: 0.0,
            day_hours: 0.0,
            resonant_period: false,
            axial_tilt: 0.0,
            escape_velocity: 0.0,
            surface_accel: 0.0,
            surface_grav: 0.0,
            rms_velocity: 0.0,
            molecule_weight: 0.0,
            volatile_gas_inventory: 0.0,
            greenhouse_effect: false,
            albedo: 0.0,
            surface_temp_kelvin: 0.0,
            day_temp_kelvin: 0.0,
            night_temp_kelvin: 0.0,
            max_temp_kelvin: 0.0,
            min_temp_kelvin: 0.0,
            surface_pressure_bar: 0.0,
            boiling_point_kelvin: 0.0,
            hydrosphere: 0.0,
            cloud_cover: 0.0,
            ice_cover: 0.0,
            moons: Vec::new(),
            rings: Vec::new(),
            length_of_year: 0.0,
            escape_velocity_km_per_sec: 0.0,
            is_tidally_locked: false,
            is_moon: false,
            is_gas_giant: false,
            is_dwarf_planet: false,
            orbit_clearing: 0.0,
            hill_sphere: 0.0,
            volcanic_activity: false,
            magnetosphere: false,
            has_collision: false,
            id: String::new(),
        }
    }

    /// Works out everything that follows from the body's mass and orbit. `primary_mass` is what it
    /// orbits, in solar masses: the star, or for a moon its planet.
    pub fn derive_planetary_environment(
        &mut self,
        star: &PrimaryStar,
        primary_mass: &f64,
        rng: &mut dyn RngCore,
    ) {
        let PrimaryStar {
            stellar_luminosity,
            stellar_surface_temp,
            age,
            ..
        } = star;
        // A moon's `a` is its distance from the planet.
        let star_distance = if self.is_moon {
            self.distance_to_primary_star
        } else {
            self.a
        };
        self.orbit_zone = orbital_zone(stellar_luminosity, star_distance);
        self.radius = size::radius_km(
            self.mass,
            self.is_gas_giant,
            self.ice_share,
            star_distance,
            *stellar_luminosity,
        );
        self.density = volume_density(&self.mass, &self.radius);
        self.orbital_period_days = period(&self.a, &self.mass, primary_mass);
        // Whether it is caught comes from a generator of its own, seeded with the number for the tilt. One follows from the
        // other, but with no pattern between them, and what is drawn after them stays the same.
        let tilt_luck: f64 = rng.gen_range(0.0..1.0);
        let caught_luck = ChaCha8Rng::seed_from_u64(tilt_luck.to_bits()).gen_range(0.0..1.0);
        self.day_hours = day_length(self, primary_mass, age, caught_luck);
        let locked = check_tidal_lock(self.day_hours, self.orbital_period_days);
        self.axial_tilt = axial_tilt(locked || self.resonant_period, tilt_luck);
        self.escape_velocity = escape_vel(&self.mass, &self.radius);
        self.surface_accel = acceleration(&self.mass, &self.radius);
        self.rms_velocity = rms_vel(
            &MOLECULAR_NITROGEN,
            &(star_distance / stellar_luminosity.sqrt()),
        );
        self.molecule_weight = molecule_limit(&self.mass, &self.radius);

        if self.is_gas_giant {
            self.surface_grav = INCREDIBLY_LARGE_NUMBER;
            self.greenhouse_effect = false;
            self.volatile_gas_inventory = INCREDIBLY_LARGE_NUMBER;
            self.surface_pressure_bar = INCREDIBLY_LARGE_NUMBER;
            self.boiling_point_kelvin = INCREDIBLY_LARGE_NUMBER;
            self.hydrosphere = INCREDIBLY_LARGE_NUMBER;
            self.albedo = about(GAS_GIANT_ALBEDO, 0.1, rng);
            // Without a surface, the temperature is that of the clouds, warmed by the star from outside
            // and by the planet's own heat from inside.
            let sunlit = eff_temp(&stellar_luminosity.sqrt(), &star_distance, &self.albedo);
            let inner = climate::giant_heat_temp(
                get_earth_mass(self.mass),
                self.surface_accel / EARTH_ACCELERATION,
            );
            self.surface_temp_kelvin = (sunlit.powi(4) + inner.powi(4)).powf(0.25);
        } else {
            self.surface_grav = gravity(&self.surface_accel);
            let starlight = stellar_luminosity / star_distance.powi(2);
            let chance = shoreline::chance_of_air(
                starlight,
                self.escape_velocity / CM_PER_KM,
                *stellar_luminosity,
            );
            let has_air = rng.gen_range(0.0..1.0) < chance;
            let climate = climate::World {
                earth_masses: get_earth_mass(self.mass),
                gravity: self.surface_grav,
                distance: star_distance,
                luminosity: *stellar_luminosity,
                star_temp: *stellar_surface_temp,
                ice: self.surface_ice(),
                nitrogen: self.nitrogen_share,
            }
            .climate(rng);
            if has_air && climate.pressure_bar >= THINNEST_AIR {
                self.surface_pressure_bar = climate.pressure_bar;
                self.surface_temp_kelvin = climate.temp_kelvin;
                self.albedo = climate.albedo;
                self.hydrosphere = climate.water;
                self.ice_cover = climate.ice;
                self.cloud_cover = climate.clouds;
                self.greenhouse_effect = climate.runaway;
                self.boiling_point_kelvin = boiling_point_kelvin(&climate.pressure_bar);
                self.volatile_gas_inventory =
                    1000.0 * climate.pressure_bar / self.surface_grav.powi(2);
            } else {
                self.surface_pressure_bar = 0.0;
                self.greenhouse_effect = false;
                self.boiling_point_kelvin = 0.0;
                self.volatile_gas_inventory = 0.0;
                airless_surface_temp(self, stellar_luminosity, &star_distance);
            }
        }

        self.hill_sphere = hill_sphere_au(&self.a, &self.e, &self.mass, primary_mass);
        self.earth_masses = get_earth_mass(self.mass);
        self.earth_radii = self.radius / EARTH_RADIUS_IN_KM;
        self.length_of_year = self.orbital_period_days / 365.25;
        self.escape_velocity_km_per_sec = self.escape_velocity / CM_PER_KM;
        self.is_tidally_locked = check_tidal_lock(self.day_hours, self.orbital_period_days);
        seasons::set_temperatures(self, star, star_distance);

        self.volcanic_activity = interior::volcanic_activity(self, *age, rng);

        // A magnetic field needs a moving, conducting inside. Air does not make one: Venus has none.
        // That volcanoes show it is a rule of thumb.
        self.magnetosphere = self.is_gas_giant || self.volcanic_activity;
    }

    /// Moves a planet out for the mass its star has lost since the planet formed.
    ///
    /// Where mass is lost evenly in all directions and slowly next to the planet's year, the orbit's size times the mass of star and
    /// planet together stays the same, and so does its eccentricity: Hadjidemetriou (1963), Icarus 2, 440, and Veras et al. (2011),
    /// MNRAS 417, 2104. They find that for most stars only bodies beyond a few hundred AU stray far from it. No
    /// planet here forms that far out. The faster a star loses its mass, the nearer in that begins. Tides that pull planets
    /// near a giant in, and gas and heat that wear them away, are left out.
    pub(crate) fn widen_orbit(&mut self, star: &PrimaryStar) {
        let wider = (star.initial_mass + self.mass) / (star.stellar_mass + self.mass);
        self.a *= wider;
        self.b *= wider;
        self.distance_to_primary_star = self.a;
        for moon in &mut self.moons {
            moon.distance_to_primary_star = self.a;
        }
    }

    /// Makes the body of what is found on its orbit, in the light its star had when planets formed.
    pub(crate) fn take_up_ice(&mut self, formation_luminosity: &f64) {
        self.orbit_zone = orbital_zone(formation_luminosity, self.a);
        self.ice_share = size::ice_at_formation(self.orbit_zone);
        let black_body = eff_temp(&formation_luminosity.sqrt(), &self.a, &0.0);
        self.nitrogen_share = climate::nitrogen_from_ice(black_body, self.ice_share);
    }

    /// Share of the surface under ice the body formed with. None lasts inside the snow line. Beyond it, bodies
    /// of half ice are covered, and others in proportion, which is a rule of thumb.
    pub fn surface_ice(&self) -> f64 {
        if self.orbit_zone > 1 {
            (self.ice_share / size::ICE_BEYOND_SNOW_LINE).min(1.0)
        } else {
            0.0
        }
    }

    /// A small body on an orbit between these bounds, made of what is found there.
    pub fn random_outer_body(
        planetesimal_inner_bound: &f64,
        planetesimal_outer_bound: &f64,
        formation_luminosity: &f64,
        rng: &mut dyn RngCore,
    ) -> Self {
        let mut random_body =
            Planetesimal::new(planetesimal_inner_bound, planetesimal_outer_bound, rng);
        random_body.mass = rng.gen_range(PLANETESIMAL_MASS..PROTOPLANET_MASS * 1.0e5);
        random_body.take_up_ice(formation_luminosity);
        // Too small to hold gas, so neither distance nor light matters.
        random_body.radius =
            size::radius_km(random_body.mass, false, random_body.ice_share, 1.0, 1.0);

        random_body
    }

    pub fn random_planet(
        star: &PrimaryStar,
        a: f64,
        e: f64,
        mass: f64,
        post_accretion_intensity: u32,
        rng: &mut dyn RngCore,
        mut events_log: Option<&mut AccreteEvents>,
    ) -> Planetesimal {
        let stellar_mass = &star.initial_mass;
        let formation_luminosity = &star.formation_luminosity();

        let mut is_gas_giant = false;
        let crit_mass = critical_limit(&B, &a, &e, formation_luminosity);
        if mass > crit_mass {
            is_gas_giant = true;
        }

        let mut is_dwarf_planet = false;
        let orbit_clearing = clearing_neightbourhood(&mass, &a, stellar_mass);
        if orbit_clearing < 1.0 {
            is_dwarf_planet = true;
        }
        let id = random_id(rng);
        let b = semi_minor_axis(a, e);

        let mut random_planet = Planetesimal {
            a,
            b,
            e,
            distance_to_primary_star: a,
            mass,
            earth_masses: 0.0,
            orbit_zone: 0,
            ice_share: 0.0,
            nitrogen_share: 0.0,
            radius: 0.0,
            earth_radii: 0.0,
            density: 0.0,
            orbital_period_days: 0.0,
            day_hours: 0.0,
            resonant_period: false,
            axial_tilt: 0.0,
            escape_velocity: 0.0,
            surface_accel: 0.0,
            surface_grav: 0.0,
            rms_velocity: 0.0,
            molecule_weight: 0.0,
            volatile_gas_inventory: 0.0,
            greenhouse_effect: false,
            albedo: 0.0,
            surface_temp_kelvin: 0.0,
            day_temp_kelvin: 0.0,
            night_temp_kelvin: 0.0,
            max_temp_kelvin: 0.0,
            min_temp_kelvin: 0.0,
            surface_pressure_bar: 0.0,
            boiling_point_kelvin: 0.0,
            hydrosphere: 0.0,
            cloud_cover: 0.0,
            ice_cover: 0.0,
            moons: Vec::new(),
            rings: Vec::new(),
            length_of_year: 0.0,
            escape_velocity_km_per_sec: 0.0,
            is_tidally_locked: false,
            is_moon: false,
            is_gas_giant,
            is_dwarf_planet,
            orbit_clearing,
            hill_sphere: 0.0,
            volcanic_activity: false,
            magnetosphere: false,
            has_collision: false,
            id,
        };

        random_planet.take_up_ice(formation_luminosity);

        for _i in 0..post_accretion_intensity {
            let Planetesimal { a, e, mass, .. } = random_planet;
            let r_inner = inner_effect_limit(&a, &e, &mass);
            let r_outer = outer_effect_limit(&a, &e, &mass);
            let mut outer_body =
                Planetesimal::random_outer_body(&r_inner, &r_outer, formation_luminosity, rng);
            planetesimals_intersect(
                &mut outer_body,
                &mut random_planet,
                formation_luminosity,
                stellar_mass,
                rng,
                events_log.as_deref_mut(),
            );
        }

        spread_rings(&mut random_planet, star.age);
        random_planet.widen_orbit(star);
        finish_planet(&mut random_planet, star, rng.next_u64());

        random_planet
    }
}
