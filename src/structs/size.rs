//! How large a body of a given mass is.

use crate::consts::*;
use crate::structs::main_sequence;
use crate::utils::interpolate;

/// Radius in Earths of solid bodies, by mass in Earths: rock and iron as in the Earth (67% and 33%),
/// and half ice, half rock.
///
/// Table 1 of Fortney, Marley and Barnes (2007), ApJ 659, 1661. The paper gives masses rounded to
/// half a decade; the exact steps are used here.
const SOLID: [(f64, f64, f64); 10] = [
    (0.01, 0.24, 0.33),
    (0.031_622_8, 0.34, 0.48),
    (0.1, 0.50, 0.69),
    (0.316_228, 0.71, 0.97),
    (1.0, 1.00, 1.36),
    (3.162_28, 1.36, 1.85),
    (10.0, 1.80, 2.48),
    (31.622_8, 2.31, 3.23),
    (100.0, 2.84, 4.03),
    (316.228, 3.29, 4.67),
];

/// Share of ice, by mass, in bodies that formed beyond the snow line. A rule of thumb: Ganymede,
/// Callisto and Titan are about that, Pluto and Triton have less.
pub const ICE_BEYOND_SNOW_LINE: f64 = 0.5;

/// Share of ice, by mass, of a body that forms in this one of Dole's zones. The snow line is the
/// inner edge of the second.
pub fn ice_at_formation(orbit_zone: i32) -> f64 {
    if orbit_zone > 1 {
        ICE_BEYOND_SNOW_LINE
    } else {
        0.0
    }
}

/// Radius in Earths of a body without a thick envelope of gas, of this mass in Earths. Below 0.01
/// Earths pressure no longer matters, so density is constant.
///
/// `ice` is its share of ice by mass, up to a half. The table has no ice and half ice; between them
/// the volumes are added up by share, which is this crate's choice.
pub fn solid_radius(earth_masses: f64, ice: f64) -> f64 {
    let (lightest, rock, half_ice) = SOLID[0];
    let (rock, half_ice) = if earth_masses < lightest {
        let scale = (earth_masses / lightest).cbrt();
        (rock * scale, half_ice * scale)
    } else {
        let read = |radii: fn(&(f64, f64, f64)) -> f64| {
            interpolate(
                SOLID.iter().map(|row| (row.0, radii(row).ln())),
                earth_masses,
            )
            .exp()
        };
        (read(|row| row.1), read(|row| row.2))
    };
    let share = (ice / ICE_BEYOND_SNOW_LINE).clamp(0.0, 1.0);
    (rock.powi(3) + share * (half_ice.powi(3) - rock.powi(3))).cbrt()
}

const NAN: f64 = f64::NAN;

/// Masses in Earths of the columns of `GIANTS`.
const GIANT_MASSES: [f64; 10] = [
    46.0, 77.0, 129.0, 215.0, 318.0, 464.0, 774.0, 1292.0, 2154.0, 3594.0,
];

/// Masses in Earths of the heavy core, for the rows of `GIANTS`.
const CORES: [f64; 4] = [10.0, 25.0, 50.0, 100.0];

/// Radii in Jupiters of giants 4.5 billion years old: for each distance in AU from a star like the Sun,
/// one row for each core and one column for each mass.
///
/// Table 4 of Fortney, Marley and Barnes (2007), ApJ 659, 1661, without its lightest planets and those
/// without a core. NaN stands for a planet the paper has no model of. The cell for 9.5 AU, a core of
/// 25 and a mass of 464 Earths is also left out: it is printed as 1.037, larger than the next heavier
/// planet and out of line with the other cores, so probably a misprint.
#[rustfmt::skip]
const GIANTS: [(f64, [[f64; 10]; 4]); 5] = [
    (0.02, [
        [1.019, 1.072, 1.123, 1.148, 1.153, 1.157, 1.160, 1.172, 1.160, 1.116],
        [0.756, 0.928, 1.032, 1.091, 1.116, 1.131, 1.145, 1.163, 1.155, 1.112],
        [NAN,   0.695, 0.891, 1.004, 1.056, 1.091, 1.121, 1.148, 1.144, 1.106],
        [NAN,   NAN,   0.613, 0.841, 0.944, 1.011, 1.076, 1.118, 1.125, 1.095],
    ]),
    (0.045, [
        [0.878, 0.964, 1.029, 1.069, 1.083, 1.092, 1.104, 1.112, 1.095, 1.050],
        [0.686, 0.846, 0.952, 1.019, 1.050, 1.069, 1.090, 1.104, 1.090, 1.047],
        [NAN,   0.648, 0.831, 0.942, 0.996, 1.033, 1.068, 1.090, 1.081, 1.042],
        [NAN,   NAN,   0.587, 0.798, 0.896, 0.961, 1.026, 1.062, 1.063, 1.032],
    ]),
    (0.1, [
        [0.858, 0.942, 1.008, 1.051, 1.067, 1.077, 1.090, 1.098, 1.080, 1.036],
        [0.675, 0.829, 0.934, 1.002, 1.034, 1.054, 1.077, 1.090, 1.075, 1.033],
        [NAN,   0.639, 0.817, 0.928, 0.982, 1.019, 1.055, 1.076, 1.066, 1.027],
        [NAN,   NAN,   0.582, 0.788, 0.884, 0.949, 1.014, 1.049, 1.049, 1.018],
    ]),
    (1.0, [
        [0.845, 0.931, 0.997, 1.041, 1.058, 1.068, 1.082, 1.090, 1.072, 1.028],
        [0.666, 0.820, 0.924, 0.993, 1.026, 1.046, 1.069, 1.082, 1.067, 1.025],
        [NAN,   0.633, 0.810, 0.920, 0.974, 1.011, 1.048, 1.068, 1.058, 1.020],
        [NAN,   NAN,   0.578, 0.782, 0.878, 0.942, 1.007, 1.041, 1.041, 1.010],
    ]),
    (9.5, [
        [0.759, 0.844, 0.911, 0.966, 0.999, 1.024, 1.048, 1.057, 1.052, 1.021],
        [0.611, 0.750, 0.849, 0.926, 0.972, NAN,   1.035, 1.050, 1.047, 1.018],
        [NAN,   0.594, 0.754, 0.865, 0.926, 0.973, 1.015, 1.037, 1.039, 1.013],
        [NAN,   NAN,   0.558, 0.746, 0.842, 0.911, 0.976, 1.012, 1.023, 1.004],
    ]),
];

/// Jupiter's equatorial radius in Earth's.
const JUPITER_RADIUS: f64 = 11.209;

/// One AU in radii of the Earth.
const EARTHS_PER_AU: f64 = KM_PER_AU / EARTH_RADIUS_IN_KM;

/// Jupiter's mass in Earths.
const JUPITER_MASS: f64 = 317.8;

/// Up to this mass in Earths a planet with gas follows the sizes of observed small planets.
const HEAVIEST_NEPTUNE: f64 = 17.0;

/// Mass in Earths of the heavy elements in a giant planet of this mass in Earths.
///
/// Thorngren et al. (2016), ApJ 831, 64, fitted to 47 planets of more than 20 Earths. Real planets
/// scatter about it by a factor of 1.8, which is not modelled.
///
/// The paper's figure is for the whole planet, but `GIANTS` has all heavy elements in a core. Taking
/// one for the other is this crate's choice. At Jupiter's mass and 9.5 AU a core of 10 Earths gives a
/// radius 10% larger than the 58 this puts there.
fn heavy_elements(earth_masses: f64) -> f64 {
    57.9 * (earth_masses / JUPITER_MASS).powf(0.61)
}

/// Radius in Earths of a giant of 46 to 3,594 Earth masses. Heavier ones get the size of the heaviest.
fn giant_radius(earth_masses: f64, sunlight_distance: f64) -> f64 {
    let core = heavy_elements(earth_masses).clamp(CORES[0], CORES[3]);
    let at = |rows: &[[f64; 10]; 4]| {
        let by_core = CORES.iter().zip(rows).filter_map(|(&c, row)| {
            let known = GIANT_MASSES
                .into_iter()
                .zip(*row)
                .filter(|(_, r)| !r.is_nan());
            // A core too heavy for this planet has no models near its mass.
            (known.clone().next()?.0 <= earth_masses)
                .then(|| (c, interpolate(known, earth_masses.min(GIANT_MASSES[9]))))
        });
        interpolate(by_core, core)
    };
    let distance = sunlight_distance.clamp(GIANTS[0].0, GIANTS[4].0);
    interpolate(GIANTS.iter().map(|(d, rows)| (*d, at(rows))), distance) * JUPITER_RADIUS
}

/// Radius in Earths of a planet with an envelope of hydrogen and helium.
///
/// `sunlight_distance` is where a planet of the Sun gets as much light, in AU. From 46 Earths up the
/// radius is that of a giant 4.5 billion years old. Young giants are up to 10% larger.
///
/// Up to 17 Earths it follows the planets observed by Müller et al. (2024), A&A 686, A296, equation 5,
/// but is never smaller than the body would be without gas. Between 17 and 46 Earths the two are
/// joined by a straight line in logarithms, which is this crate's choice.
///
/// A body heavy enough to burn hydrogen is a star, and gets the size of one. So do some that form around
/// stars much heavier than the Sun. Brown dwarfs, between that and the heaviest giant modelled, are
/// joined to both by a straight line too.
pub fn gas_radius(earth_masses: f64, sunlight_distance: f64, ice: f64) -> f64 {
    let neptune = |m: f64| {
        let observed = if m < 4.37 {
            1.02 * m.powf(0.27)
        } else {
            0.56 * m.powf(0.67)
        };
        observed.max(solid_radius(m, ice))
    };
    let star = |m: f64| {
        main_sequence::radius_au(m / EARTH_MASSES_PER_SOLAR_MASS, MAX_SYSTEM_AGE) * EARTHS_PER_AU
    };
    let lightest_star = main_sequence::LIGHTEST_STAR * EARTH_MASSES_PER_SOLAR_MASS;
    let heaviest_giant = GIANT_MASSES[9];
    if earth_masses <= HEAVIEST_NEPTUNE {
        neptune(earth_masses)
    } else if earth_masses >= lightest_star {
        star(earth_masses)
    } else if earth_masses > heaviest_giant {
        let ends = [
            (
                heaviest_giant,
                giant_radius(heaviest_giant, sunlight_distance).ln(),
            ),
            (lightest_star, star(lightest_star).ln()),
        ];
        interpolate(ends.into_iter(), earth_masses).exp()
    } else if earth_masses >= GIANT_MASSES[0] {
        giant_radius(earth_masses, sunlight_distance)
    } else {
        let ends = [
            (HEAVIEST_NEPTUNE, neptune(HEAVIEST_NEPTUNE).ln()),
            (
                GIANT_MASSES[0],
                giant_radius(GIANT_MASSES[0], sunlight_distance).ln(),
            ),
        ];
        interpolate(ends.into_iter(), earth_masses).exp()
    }
}

/// Radius in km of a body of this mass in solar masses and this share of ice, `distance` AU from a
/// star of this luminosity in solar units.
pub fn radius_km(mass: f64, giant: bool, ice: f64, distance: f64, luminosity: f64) -> f64 {
    let earth_masses = mass * EARTH_MASSES_PER_SOLAR_MASS;
    let radius = if giant {
        gas_radius(earth_masses, distance / luminosity.sqrt(), ice)
    } else {
        solid_radius(earth_masses, ice)
    };
    radius * EARTH_RADIUS_IN_KM
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solid_bodies_are_as_large_as_the_real_ones() {
        // Mass and radius in Earths. Mercury is left out: 70% of it is iron.
        for (name, mass, radius, icy) in [
            ("Moon", 0.0123, 0.273, false),
            ("Mars", 0.1074, 0.532, false),
            ("Venus", 0.815, 0.950, false),
            ("Earth", 1.0, 1.0, false),
            ("Ganymede", 0.0248, 0.413, true),
            ("Callisto", 0.0180, 0.378, true),
            ("Titan", 0.0225, 0.404, true),
        ] {
            let ours = solid_radius(mass, if icy { 0.5 } else { 0.0 });
            assert!((ours / radius - 1.0).abs() < 0.08, "{name}: {ours}");
        }
    }

    /// An independent check: table 2 of Zeng, Sasselov and Jacobsen (2016), ApJ 819, 127. The
    /// columns are 30% iron and 50% water. Its water planets are up to 10% smaller.
    #[test]
    fn agrees_with_another_model_of_planet_interiors() {
        for (mass, rock, half_water) in [
            (0.125, 0.547, 0.697),
            (0.5, 0.823, 1.039),
            (1.0, 1.005, 1.27),
            (2.0, 1.22, 1.54),
            (4.0, 1.47, 1.85),
            (8.0, 1.75, 2.21),
            (16.0, 2.06, 2.61),
        ] {
            let ratio = solid_radius(mass, 0.0) / rock;
            assert!((ratio - 1.0).abs() < 0.04, "{mass} rock: {ratio}");
            let ratio = solid_radius(mass, 0.5) / half_water;
            assert!((ratio - 1.0).abs() < 0.11, "{mass} ice: {ratio}");
        }
    }

    #[test]
    fn heavier_solid_bodies_are_larger() {
        for ice in [0.0, 0.2, 0.5] {
            let (mut mass, mut last) = (1e-12, 0.0);
            while mass < 3000.0 {
                let now = solid_radius(mass, ice);
                assert!(now > last && now.is_finite(), "{mass}: {now} after {last}");
                last = now;
                mass *= 1.03;
            }
        }
    }

    #[test]
    fn giants_are_as_large_as_the_real_ones() {
        // Mean radii in Earths. Jupiter comes out 6% too small, because it has about half the heavy
        // elements of the average exoplanet of its mass. Uranus, at 14.5 Earths, comes out 15% too small.
        for (name, mass, distance, radius) in [
            ("Jupiter", 317.8, 5.2, 10.97),
            ("Saturn", 95.2, 9.58, 9.14),
            ("Neptune", 17.15, 30.07, 3.86),
        ] {
            let ours = gas_radius(mass, distance, 0.5);
            assert!((ours / radius - 1.0).abs() < 0.07, "{name}: {ours}");
        }
    }

    #[test]
    fn sizes_of_giants_have_no_jumps() {
        for distance in [0.001, 0.02, 0.07, 0.5, 5.0, 40.0] {
            let mut mass = 0.5;
            let mut last = gas_radius(mass, distance, 0.5);
            while mass < 300_000.0 {
                mass *= 1.005;
                let now = gas_radius(mass, distance, 0.5);
                assert!(
                    (now / last - 1.0).abs() < 0.03,
                    "{distance} AU, {mass}: {last} to {now}"
                );
                assert!(
                    now >= solid_radius(mass, 0.5),
                    "{distance} AU, {mass}: {now}"
                );
                last = now;
            }
        }
    }

    #[test]
    fn heat_swells_giants() {
        assert!(gas_radius(318.0, 0.02, 0.0) > 1.1 * gas_radius(318.0, 9.5, 0.0));
    }

    #[test]
    fn a_body_as_heavy_as_a_star_is_as_large_as_one() {
        // The heaviest giant modelled is about Jupiter's size.
        assert!((11.0..11.6).contains(&gas_radius(3594.0, 1.0, 0.0)));
        assert!((11.0..11.6).contains(&gas_radius(3600.0, 1.0, 0.0)));
        // 0.275 solar masses, from the stored system of 60. It was 12 Earths across.
        let radii = gas_radius(91_531.0, 1.0, 0.5) * EARTH_RADIUS_IN_KM / KM_PER_AU / SOLAR_RADIUS;
        assert!((0.29..0.32).contains(&radii), "{radii} solar radii");
    }

    #[test]
    fn ice_makes_a_body_larger_by_its_share() {
        let of = |ice| solid_radius(1.0, ice);
        assert_eq!((of(0.0), of(0.5)), (1.0, 1.36));
        // Halfway in volume.
        assert!((of(0.25).powi(3) - (1.0 + 1.36_f64.powi(3)) / 2.0).abs() < 1e-9);
    }
}
