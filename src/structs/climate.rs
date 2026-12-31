//! The air of a rocky world, and how warm it is.
//!
//! How starlight and an atmosphere set the temperature follows published physics. **How much gas and
//! water a world has does not**: nobody can predict that yet. Those amounts are rules of thumb, scaled
//! from Venus, Earth, Mars and Titan, and are marked as such.

use crate::consts::SIGMA;
use crate::enviro::{eff_temp, ice_fraction};
use crate::structs::habitable_zone::{maximum_greenhouse_flux, runaway_greenhouse_flux};
use crate::structs::size::ICE_BEYOND_SNOW_LINE;
use rand::{Rng, RngCore};
use std::f64::consts::TAU;

/// Diffusivity factor: thermal radiation leaves at a slant.
const DIFFUSIVITY: f64 = 1.66;

/// `4 beta / n` of Robinson and Catling: how temperature falls with optical depth where air is mixed.
/// For carbon dioxide on Venus, from their table 1 (gamma 1.3, alpha 0.8, n = 1).
const VENUS_MIXING: f64 = 4.0 * 0.8 * (0.3 / 1.3);

/// The same for nitrogen on Earth (gamma 1.4, alpha 0.6 for moist air, n = 2).
const EARTH_MIXING: f64 = 4.0 * 0.6 * (0.4 / 1.4) / 2.0;

/// Infrared optical depth of Venus's 92 bar (Robinson and Catling 2012, table 1), and its gravity in Earths.
const VENUS_DEPTH: f64 = 400.0;
const VENUS_BAR: f64 = 92.0;
const VENUS_GRAVITY: f64 = 0.905;

/// Infrared optical depth of 1 bar of ordinary air. Fitted here to give Earth its 288 K. The same paper
/// has about 2.4 for Titan and 5 for Jupiter, at very different gravities. By theory the depth is also
/// divided by gravity, but that would make Titan far too warm, so it is left out.
const EARTH_DEPTH: f64 = 1.87;

/// Share of the starlight thrown back. Mars, Titan (0.27), Earth, and Venus with its clouds.
const BARE_ALBEDO: f64 = 0.25;
const EARTH_ALBEDO: f64 = 0.30;
const VENUS_ALBEDO: f64 = 0.76;

/// The lightest planet, in Earths, with volcanoes and plates that return carbon dioxide to the air:
/// Williams, Kasting and Wade (1997), Nature 385, 234, as quoted by Heller and Barnes (2013).
pub(crate) const LIGHTEST_CARBON_CYCLE: f64 = 0.23;

/// Carbon dioxide in bar at the zone's outer edge (Kopparapu et al. 2013, ApJ 765, 131) and on Earth.
const OUTER_EDGE_CO2: f64 = 8.0;
const EARTH_CO2: f64 = 4.2e-4;

/// Where Earth lies in the Sun's habitable zone, by starlight: 0 at the outer edge, 1 at the inner.
const EARTH_PLACE: f64 = (1.0 - 0.356) / (1.107 - 0.356);

/// Rules of thumb. Pressure in bar is one of these numbers times gravity squared, both in Earths, which
/// is what a world has if gas is a fixed share of its mass.
///
/// - `RELEASED`: Venus, with its carbon dioxide in the air.
/// - `LOCKED`: Earth, with its carbon dioxide in rock and only nitrogen left.
/// - `ICY`: Titan, whose ices held nitrogen.
const RELEASED: f64 = 151.0;
const LOCKED: f64 = 1.013;
const ICY: f64 = 76.0;

/// Rocky worlds lighter than Earth have less gas for their mass, by this power of it. It makes the rule
/// for Earth give Mars its 0.006 bar.
const SMALL_WORLD_LOSS: f64 = 1.42;

/// Temperatures in K of black bodies whose ices held no nitrogen, and as much as Titan's. Jupiter's large
/// moons, at 122 K, have no air; Titan, at 90 K, has. The straight line between them is a rule of thumb.
const NITROGEN_ICE: (f64, f64) = (120.0, 90.0);

/// How much nitrogen a body got with its ice, where Titan is 1. It depends on where the body formed, as
/// the temperature of a black body there, and on its share of ice.
pub fn nitrogen_from_ice(formation_temp: f64, ice_share: f64) -> f64 {
    let (none, all) = NITROGEN_ICE;
    let held = ((none - formation_temp) / (none - all)).clamp(0.0, 1.0);
    held * ice_share / ICE_BEYOND_SNOW_LINE
}

/// Spread of the amounts of gas and water between worlds, as a standard deviation in natural logarithm:
/// about a factor of two.
const SPREAD: f64 = 0.7;

/// Where water freezes, in K.
const FREEZING: f64 = 273.15;

/// Share of Earth's surface under water.
const EARTH_WATER: f64 = 0.71;

/// Temperature of the surface over the equilibrium temperature, for an atmosphere of this infrared
/// optical depth in which only the lower part is mixed.
///
/// Robinson and Catling (2012), ApJ 757, 104, equations 13, 24, 27 and 28 with no sunlight absorbed
/// above the ground. `mixing` is their `4 beta / n`. They match temperature and upward heat where mixing
/// begins; that depth is found by bisection.
fn surface_warming(optical_depth: f64, mixing: f64) -> f64 {
    let ground = DIFFUSIVITY * optical_depth;
    if ground < 1.0e-4 {
        return 1.0;
    }
    const STEPS: usize = 64;
    // Upward heat at depth `top` over that of a black body there, less what a still atmosphere sends up.
    let surplus = |top: f64| {
        let range = (ground - top).min(20.0);
        let step = range / STEPS as f64;
        let heat = |up: f64| ((top + up) / top).powf(mixing) * (-up).exp();
        // Simpson's rule.
        let sum: f64 = (0..=STEPS)
            .map(|i| {
                let weight = match i {
                    0 | STEPS => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                weight * heat(step * i as f64)
            })
            .sum();
        sum * step / 3.0 + heat(ground - top) - (2.0 + top) / (1.0 + top)
    };
    let (mut low, mut high) = (ground * 1.0e-9, ground);
    for _ in 0..45 {
        let middle = (low * high).sqrt();
        if surplus(middle) > 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    let top = (low * high).sqrt();
    ((1.0 + top) / 2.0 * (ground / top).powf(mixing)).powf(0.25)
}

/// Pressure in bar of the vapor over nitrogen, frozen or liquid. Clausius-Clapeyron through the triple point
/// (63.15 K, 0.125 bar) and Pluto (37 K, 11 microbar), or the boiling point (77.36 K, 1.013 bar).
///
/// Above 126.2 K nitrogen cannot be liquid, and there is no such limit. Going on with the same curve is a rule of
/// thumb: a world whose star brightens lets go of what it froze bit by bit, and not all at once.
fn nitrogen_vapor(temp: f64) -> f64 {
    let heat = if temp < 63.15 { 834.0 } else { 719.0 };
    0.125 * (heat * (1.0 / 63.15 - 1.0 / temp)).exp()
}

/// A number drawn from a normal distribution around 0, with a standard deviation of 1.
pub(crate) fn normal(rng: &mut dyn RngCore) -> f64 {
    let radius = (-2.0 * (1.0 - rng.gen_range(0.0..1.0_f64)).ln()).sqrt();
    radius * (TAU * rng.gen_range(0.0..1.0_f64)).cos()
}

/// A factor drawn from a log-normal distribution, 1 in the middle.
fn scatter(rng: &mut dyn RngCore) -> f64 {
    (SPREAD * normal(rng)).exp()
}

/// Temperature in K a giant would have from its own heat alone.
///
/// Jupiter gives off 7.485 W/m2 of its own: Li et al. (2018), Nature Communications 9, 3709. The same heat
/// for each kilogram in every giant is a rule of thumb. It fits Saturn; Uranus and Neptune, under 46
/// Earths, have much less and are given none. The age of the planet is not used.
pub fn giant_heat_temp(earth_masses: f64, gravity: f64) -> f64 {
    const JUPITER_HEAT: f64 = 7.485;
    const JUPITER_GRAVITY: f64 = 2.53;
    if earth_masses < 46.0 {
        return 0.0;
    }
    (JUPITER_HEAT * gravity / JUPITER_GRAVITY / SIGMA).powf(0.25)
}

/// What decides the climate of a rocky world that kept its air.
#[derive(Debug, Clone, Copy)]
pub struct World {
    pub earth_masses: f64,
    /// In units of Earth's.
    pub gravity: f64,
    /// Distance to the star in AU, its luminosity in solar units and its surface temperature in K.
    pub distance: f64,
    pub luminosity: f64,
    pub star_temp: f64,
    /// Share of the surface under ice that it formed with.
    pub ice: f64,
    /// Nitrogen that came with the ice: see `nitrogen_from_ice`.
    pub nitrogen: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Climate {
    pub pressure_bar: f64,
    pub temp_kelvin: f64,
    pub albedo: f64,
    pub water: f64,
    pub ice: f64,
    pub clouds: f64,
    /// Too much starlight for oceans: all the carbon dioxide is in the air, as on Venus.
    pub runaway: bool,
}

impl World {
    fn equilibrium_temp(&self, albedo: f64) -> f64 {
        eff_temp(&self.luminosity.sqrt(), &self.distance, &albedo)
    }

    /// Bars of gas, if this rule of thumb holds.
    fn gas(&self, rule: f64) -> f64 {
        rule * self.gravity.powi(2) * self.earth_masses.min(1.0).powf(SMALL_WORLD_LOSS)
    }

    pub fn climate(&self, rng: &mut dyn RngCore) -> Climate {
        let (gas_scatter, water_scatter) = (scatter(rng), scatter(rng));
        let starlight = self.luminosity / self.distance.powi(2);
        let inner = runaway_greenhouse_flux(self.star_temp, self.earth_masses);
        let outer = maximum_greenhouse_flux(self.star_temp);

        if starlight > inner {
            let pressure_bar = self.gas(RELEASED) * gas_scatter;
            // Rule of thumb: Venus's clouds from 1 bar up, none at 0.01 bar.
            let clouds = (pressure_bar.log10() / 2.0 + 1.0).clamp(0.0, 1.0);
            let albedo = BARE_ALBEDO + (VENUS_ALBEDO - BARE_ALBEDO) * clouds;
            // As much gas as on Venus dims more where gravity is weaker.
            let depth = VENUS_DEPTH * pressure_bar / VENUS_BAR * VENUS_GRAVITY / self.gravity;
            return Climate {
                pressure_bar,
                temp_kelvin: self.equilibrium_temp(albedo) * surface_warming(depth, VENUS_MIXING),
                albedo,
                water: 0.0,
                ice: 0.0,
                clouds,
                runaway: true,
            };
        }

        // Rule of thumb: water is a fixed share of the mass, so heavier worlds have deeper seas.
        let sea = if self.earth_masses < LIGHTEST_CARBON_CYCLE {
            0.0
        } else {
            (EARTH_WATER * self.gravity * water_scatter).min(1.0)
        };

        if starlight > outer && self.earth_masses >= LIGHTEST_CARBON_CYCLE {
            // Weathering takes carbon dioxide out of warm air faster than out of cold air, which holds
            // the temperature above freezing across the zone: Walker, Hays and Kasting (1981), J.
            // Geophys. Res. 86, 9776. That is what the zone's outer edge assumes. The straight line
            // from 273 K there through Earth's 288 K is a rule of thumb.
            let place = (starlight - outer) / (inner - outer);
            let temp_kelvin = FREEZING + 14.85 * place / EARTH_PLACE;
            let carbon_dioxide =
                OUTER_EDGE_CO2 * (EARTH_CO2 / OUTER_EDGE_CO2).powf(place / EARTH_PLACE);
            return Climate {
                pressure_bar: self.gas(LOCKED) * gas_scatter + carbon_dioxide,
                temp_kelvin,
                albedo: EARTH_ALBEDO,
                water: sea,
                ice: ice_fraction(&sea, &temp_kelvin),
                clouds: 0.67 * sea / EARTH_WATER.max(sea),
                runaway: false,
            };
        }

        // Too cold for seas, or too small to recycle its carbon: nitrogen, with the rest frozen out.
        let equilibrium = self.equilibrium_temp(BARE_ALBEDO);
        let from_ice = ICY * self.gravity.powi(2) * self.nitrogen;
        let mut pressure_bar = (self.gas(LOCKED) + from_ice) * gas_scatter;
        // The rest is frozen or liquid. Air this thick warms the ground, and could keep more of it up,
        // but it would first have to be there: this is a world that began cold.
        pressure_bar = pressure_bar.min(nitrogen_vapor(equilibrium));
        let depth = EARTH_DEPTH * pressure_bar.powi(2);
        let mut temp_kelvin = equilibrium * surface_warming(depth, EARTH_MIXING);
        if starlight <= outer {
            // This crate's choice. Beyond the zone's outer edge carbon dioxide cannot melt ice. Hydrogen
            // could, but no world here has air of it. The rule for ordinary air, which includes some
            // water vapor, would melt it too under several bars.
            temp_kelvin = temp_kelvin.min(FREEZING);
        }
        Climate {
            pressure_bar,
            temp_kelvin,
            albedo: BARE_ALBEDO,
            water: 0.0,
            ice: self.ice + (1.0 - self.ice) * sea,
            clouds: 0.0,
            runaway: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    fn world(earth_masses: f64, gravity: f64, distance: f64, icy: bool) -> World {
        World {
            earth_masses,
            gravity,
            distance,
            luminosity: 1.0,
            star_temp: 5772.0,
            ice: if icy { 1.0 } else { 0.0 },
            nitrogen: nitrogen_from_ice(278.8 / distance.sqrt(), if icy { 0.5 } else { 0.0 }),
        }
    }

    /// The median of many draws of one property.
    fn usual(world: World, of: fn(&Climate) -> f64) -> f64 {
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let mut all: Vec<f64> = (0..501).map(|_| of(&world.climate(&mut rng))).collect();
        all.sort_by(f64::total_cmp);
        all[250]
    }

    #[test]
    fn the_worlds_the_rules_were_fitted_to_come_out_right() {
        for (name, world, bar, kelvin) in [
            ("Venus", world(0.815, 0.905, 0.723, false), 92.0, 737.0),
            ("Earth", world(1.0, 1.0, 1.0, false), 1.013, 288.0),
            ("Mars", world(0.107, 0.379, 1.524, false), 0.006, 210.0),
        ] {
            let pressure = usual(world, |c| c.pressure_bar);
            let temp = usual(world, |c| c.temp_kelvin);
            assert!((pressure / bar - 1.0).abs() < 0.2, "{name}: {pressure} bar");
            assert!((temp / kelvin - 1.0).abs() < 0.05, "{name}: {temp} K");
        }
    }

    /// An independent check: only Titan's pressure was used, not its temperature.
    #[test]
    fn titan_has_about_its_real_temperature() {
        let temp = usual(world(0.0225, 0.138, 9.58, true), |c| c.temp_kelvin);
        assert!((temp / 94.0 - 1.0).abs() < 0.15, "{temp} K");
    }

    #[test]
    fn jupiters_large_moons_have_no_air_worth_the_name() {
        let ganymede = world(0.0248, 0.146, 5.2, true);
        assert!(usual(ganymede, |c| c.pressure_bar) < 1.0e-3);
        // Pluto's nitrogen is frozen: 11 microbar.
        let pluto = world(0.0022, 0.063, 39.5, true);
        assert!(usual(pluto, |c| c.pressure_bar) < 1.0e-3);
    }

    #[test]
    fn nitrogen_boils_where_it_does() {
        for (kelvin, bar) in [
            (37.0, 1.1e-5),
            (63.15, 0.125),
            (77.36, 1.013),
            (94.0, 4.9),
            (120.0, 25.1),
        ] {
            let ours = nitrogen_vapor(kelvin);
            assert!((ours / bar - 1.0).abs() < 0.12, "{kelvin} K: {ours}");
        }
    }

    /// Moved outward a fiftieth of an AU at a time, past where nitrogen came with the ice (from 5.4 AU)
    /// and where it freezes (16.9 AU).
    #[test]
    fn cold_worlds_change_little_from_one_orbit_to_the_next() {
        for (mass, gravity) in [
            (0.0225, 0.138),
            (0.1, 0.36),
            (0.7, 0.88),
            (2.0, 0.9),
            (5.0, 1.3),
        ] {
            for seed in 0..6 {
                let at = |step: u32| {
                    let here = world(mass, gravity, 4.1 + 0.02 * f64::from(step), true);
                    here.climate(&mut ChaCha8Rng::seed_from_u64(seed))
                };
                let mut last = at(0);
                for step in 1..1000 {
                    let now = at(step);
                    let change = (now.temp_kelvin - last.temp_kelvin).abs();
                    assert!(change < 15.0, "{mass} {step}: {last:?} {now:?}");
                    last = now;
                }
            }
        }
    }

    /// A world that formed cold, as its star brightens. At 5.6 times the Sun's light it passes 126 K.
    #[test]
    fn a_brightening_star_frees_nitrogen_bit_by_bit() {
        for seed in 0..8 {
            let at = |step: u32| {
                let mut here = world(0.7, 0.88, 10.0, true);
                here.luminosity = 1.0 + 0.02 * f64::from(step);
                here.nitrogen = 1.0;
                here.climate(&mut ChaCha8Rng::seed_from_u64(seed))
            };
            let mut last = at(0);
            for step in 1..400 {
                let now = at(step);
                let grown = now.pressure_bar / last.pressure_bar;
                assert!((0.999..1.12).contains(&grown), "{step}: {last:?} {now:?}");
                last = now;
            }
        }
    }

    #[test]
    fn a_trace_of_ice_brings_a_trace_of_nitrogen() {
        let with = |ice: f64| {
            let mut here = world(0.1, 0.4, 10.0, false);
            (here.ice, here.nitrogen) = (2.0 * ice, nitrogen_from_ice(88.0, ice));
            here.climate(&mut ChaCha8Rng::seed_from_u64(1))
        };
        let (none, trace, some) = (with(0.0), with(1.0e-12), with(0.25));
        assert!((trace.pressure_bar / none.pressure_bar - 1.0).abs() < 1.0e-6);
        assert!((trace.temp_kelvin - none.temp_kelvin).abs() < 1.0e-6);
        assert!(some.pressure_bar > 10.0 * none.pressure_bar);
    }

    #[test]
    fn warming_grows_with_optical_depth() {
        assert!((surface_warming(1.0e-5, EARTH_MIXING) - 1.0).abs() < 1.0e-3);
        let mut last = 1.0;
        for step in 0..140 {
            let depth = 1.0e-4 * 1.2_f64.powi(step);
            for mixing in [EARTH_MIXING, VENUS_MIXING] {
                assert!(surface_warming(depth, mixing).is_finite());
            }
            let now = surface_warming(depth, EARTH_MIXING);
            assert!(now >= last - 1.0e-6, "{depth}: {now} after {last}");
            last = now;
        }
    }

    /// Just outside the zone and just inside it, for the same worlds.
    #[test]
    fn the_outer_edge_of_the_zone_is_where_water_freezes() {
        let edge = maximum_greenhouse_flux(5772.0);
        for (mass, gravity) in [(0.3, 0.6), (1.0, 1.0), (2.0, 1.36), (5.0, 2.0), (10.0, 3.1)] {
            for seed in 0..200 {
                let [outside, inside] = [0.9999, 1.0001].map(|share| {
                    let here = world(mass, gravity, (edge * share).sqrt().recip(), false);
                    here.climate(&mut ChaCha8Rng::seed_from_u64(seed))
                });
                assert!(outside.temp_kelvin <= FREEZING, "{mass}: {outside:?}");
                assert_eq!(outside.water, 0.0);
                assert!(inside.temp_kelvin >= outside.temp_kelvin);
                assert!((inside.temp_kelvin - FREEZING).abs() < 0.1);
            }
        }
    }

    #[test]
    fn seas_need_the_right_starlight_and_mass() {
        let mut rng = ChaCha8Rng::seed_from_u64(2);
        let mut wet = |w: World| w.climate(&mut rng).water > 0.0;
        assert!(wet(world(1.0, 1.0, 1.0, false)) && wet(world(1.0, 1.0, 1.6, false)));
        assert!(!wet(world(1.0, 1.0, 0.9, false)), "too hot");
        assert!(!wet(world(1.0, 1.0, 1.8, false)), "too cold");
        assert!(!wet(world(0.1, 0.4, 1.0, false)), "too small");
    }
}
