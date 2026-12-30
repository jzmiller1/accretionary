//! What a star of a given mass is like, from published tables and relations.

use crate::consts::SOLAR_RADIUS;
use crate::utils::interpolate;

/// Main-sequence stars: mass, log10 of luminosity, and radius, in solar units.
///
/// Mean values by spectral type from Mamajek's "A Modern Mean Dwarf Stellar Color and Effective
/// Temperature Sequence", version 2022.04.16, <https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt>,
/// which extends table 5 of Pecaut and Mamajek (2013), ApJS 208, 9. He calls the masses tentative.
///
/// A selection of rows in which luminosity rises with mass throughout. The table's own G2V row is
/// replaced by the Sun, which is 1 by definition (the row has 0.01 and 1.012).
const DWARFS: [(f64, f64, f64); 32] = [
    (0.075, -3.82, 0.097), // L2V
    (0.080, -3.47, 0.104),
    (0.090, -3.19, 0.120),
    (0.102, -2.98, 0.137), // M6V
    (0.123, -2.79, 0.156),
    (0.162, -2.52, 0.196),
    (0.184, -2.40, 0.217),
    (0.23, -2.14, 0.274),
    (0.27, -2.03, 0.300),
    (0.37, -1.79, 0.361),
    (0.44, -1.54, 0.446),
    (0.50, -1.39, 0.501),
    (0.57, -1.16, 0.588), // M0V
    (0.64, -1.00, 0.630),
    (0.73, -0.69, 0.713),
    (0.82, -0.43, 0.783),
    (0.88, -0.34, 0.813), // K0V
    (0.94, -0.17, 0.914),
    (1.0, 0.0, 1.0),
    (1.06, 0.13, 1.100), // G0V
    (1.18, 0.29, 1.221),
    (1.33, 0.56, 1.473),
    (1.46, 0.71, 1.622),
    (1.61, 0.86, 1.728), // F0V
    (2.18, 1.58, 2.193), // A0V
    (2.75, 1.86, 2.49),
    (3.92, 2.48, 2.94),
    (5.4, 2.99, 3.61),
    (7.3, 3.43, 4.06),
    (11.8, 4.13, 5.71),
    (17.7, 4.65, 7.16),  // B0V
    (59.0, 5.82, 13.43), // O3V
];

/// The lightest star that burns hydrogen, about where the table ends. Lighter bodies only cool.
pub(crate) const LIGHTEST_STAR: f64 = 0.075;

/// Brown dwarfs up to this mass, in solar masses, follow the cooling law. Between it and
/// `LIGHTEST_STAR` the two are joined by a straight line in logarithms, which is this crate's choice.
const HEAVIEST_COOLING: f64 = 0.070;

/// Radius of brown dwarfs, in solar radii: the table's rows from L3V to Y0V lie between 0.087 and
/// 0.104, whatever the temperature. Lighter bodies down to about Saturn's mass are much the same size.
const COOLING_RADIUS: f64 = 0.1;

/// The youngest age in years modelled. Younger bodies get the light and size of this one, which are too
/// little: they are still shrinking.
pub const YOUNGEST: f64 = 1.0e8;

/// The age in years from which bodies follow the cooling law and stars the table above. The table is of stars
/// of all ages, but those of 0.075 solar masses and more dim little after this.
const SETTLED: f64 = 1.0e9;

/// Small stars and brown dwarfs `YOUNGEST` years old: mass, log10 of luminosity, and radius, in solar units.
///
/// Baraffe et al. (2015), A&A 577, A42, <https://perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir/>. The first and
/// last rows are not theirs. They are what the cooling law and the table above give, to join them.
const YOUNG: [(f64, f64, f64); 14] = [
    (0.02, -4.1485, 0.1),
    (0.03, -3.74, 0.124),
    (0.04, -3.36, 0.130),
    (0.05, -3.15, 0.139),
    (0.06, -3.00, 0.148),
    (0.07, -2.87, 0.158),
    (0.08, -2.76, 0.167),
    (0.10, -2.61, 0.185),
    (0.13, -2.43, 0.211),
    (0.17, -2.25, 0.243),
    (0.20, -2.14, 0.265),
    (0.30, -1.87, 0.333),
    (0.40, -1.65, 0.399),
    (0.50, -1.39, 0.501),
];

/// Goes from the value for a young body to that for a settled one, in logarithms of age and value. `young`
/// reads the logarithm of the value from a row of `YOUNG`.
fn settle(mass: f64, age: f64, settled: f64, young: fn(&(f64, f64, f64)) -> f64) -> f64 {
    if age >= SETTLED || !(YOUNG[0].0..YOUNG[13].0).contains(&mass) {
        return settled;
    }
    let young = interpolate(YOUNG.iter().map(|row| (row.0, young(row))), mass);
    let ends = [(YOUNGEST, young), (SETTLED, settled.log10())];
    10_f64.powf(interpolate(ends.into_iter(), age.max(YOUNGEST)))
}

/// Luminosity in solar units of a cooling body, mass in solar masses and age in years.
///
/// Equation 1 of Burrows et al. (2001), Rev. Mod. Phys. 73, 719, with their reference opacity. It is
/// for old bodies of about 0.0005 to 0.07 solar masses.
fn cooling_luminosity(mass: f64, age: f64) -> f64 {
    4.0e-5 * (1.0e9 / age.max(YOUNGEST)).powf(1.3) * (mass / 0.05).powf(2.64)
}

/// Luminosity in solar units of a star with this mass, in solar masses. The age, in years, matters below
/// the lightest true stars, and for stars of less than half a solar mass in their first billion years.
pub fn luminosity(mass: f64, age: f64) -> f64 {
    // Before it has settled, this is one of the two ends to go between.
    let settled = settled_luminosity(mass, age.max(SETTLED));
    if mass < YOUNG[0].0 {
        return cooling_luminosity(mass, age);
    }
    settle(mass, age, settled, |row| row.1)
}

fn settled_luminosity(mass: f64, age: f64) -> f64 {
    if mass <= HEAVIEST_COOLING {
        return cooling_luminosity(mass, age);
    }
    let star = |m| interpolate(DWARFS.iter().map(|d| (d.0, d.1)), m);
    if mass >= LIGHTEST_STAR {
        return 10_f64.powf(star(mass));
    }
    let ends = [
        (
            HEAVIEST_COOLING,
            cooling_luminosity(HEAVIEST_COOLING, age).log10(),
        ),
        (LIGHTEST_STAR, star(LIGHTEST_STAR)),
    ];
    10_f64.powf(interpolate(ends.into_iter(), mass))
}

/// Radius in AU of a main-sequence star or brown dwarf of this mass, in solar masses, and age in years.
pub fn radius_au(mass: f64, age: f64) -> f64 {
    let radius = if mass < LIGHTEST_STAR {
        COOLING_RADIUS
    } else {
        interpolate(DWARFS.iter().map(|d| (d.0, d.2.ln())), mass).exp()
    };
    settle(mass, age, radius, |row| row.2.log10()) * SOLAR_RADIUS
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::structs::primary_star::stellar_surface_temp;

    const AGE: f64 = 5.0e9;

    #[test]
    fn the_sun_is_one() {
        assert!((luminosity(1.0, AGE) - 1.0).abs() < 1e-12);
        assert!((radius_au(1.0, AGE) / SOLAR_RADIUS - 1.0).abs() < 1e-12);
    }

    #[test]
    fn heavier_stars_are_brighter() {
        for age in [0.0, YOUNGEST, 2.0e8, 5.0e8, SETTLED, AGE] {
            let mut last = 0.0;
            let mut mass = 0.0003;
            while mass < 80.0 {
                let now = luminosity(mass, age);
                assert!(now > last && now.is_finite(), "{mass}: {now} after {last}");
                // Later, brown dwarfs fall far behind the lightest stars.
                let smooth = age > SETTLED || last == 0.0 || now < 1.4 * last;
                assert!(smooth, "{mass}: {now} after {last}");
                last = now;
                mass *= 1.01;
            }
        }
    }

    /// Mass, log10 of luminosity and temperature of Baraffe et al. (2015), at ages not used here. Halfway
    /// through youth the light is what a straight line gives, and at a billion years it comes from the
    /// other sources.
    #[test]
    fn small_stars_age_as_others_find() {
        for (age, rows) in [
            (
                1.2e8,
                [
                    (0.05, -3.23, 2471.0),
                    (0.075, -2.88, 2810.0),
                    (0.1, -2.67, 2978.0),
                    (0.2, -2.18, 3268.0),
                ],
            ),
            (
                1.0e9,
                [
                    (0.07, -3.85, 2047.0),
                    (0.08, -3.51, 2400.0),
                    (0.1, -3.06, 2810.0),
                    (0.2, -2.32, 3261.0),
                ],
            ),
        ] {
            for (mass, light, temp) in rows {
                let ours = luminosity(mass, age);
                assert!((ours.log10() - light).abs() < 0.17, "{mass} {age}: {ours}");
                let ours = stellar_surface_temp(radius_au(mass, age), ours);
                assert!((ours / temp - 1.0).abs() < 0.12, "{mass} {age}: {ours} K");
            }
        }
    }

    /// An independent check: table 4 of Eker et al. (2018), MNRAS 479, 5491, fitted to 509 stars in
    /// eclipsing binaries, which scatter about it by 0.08 to 0.17 in log10. Above 0.72 solar masses
    /// the two agree about that well. Red dwarfs of 0.18 to 0.45 solar masses are brighter here, by
    /// 0.10 on average and 0.17 at most.
    #[test]
    fn agrees_with_stars_weighed_in_eclipsing_binaries() {
        for (from, to, slope, constant) in [
            (0.179, 0.45, 2.028, -0.976),
            (0.45, 0.72, 4.572, -0.102),
            (0.72, 1.05, 5.743, -0.007),
            (1.05, 2.40, 4.329, 0.010),
            (2.4, 7.0, 3.967, 0.093),
            (7.0, 31.0, 2.865, 1.105),
        ] {
            for step in 0..=10 {
                let mass: f64 = from + (to - from) * f64::from(step) / 10.0;
                let eker = slope * mass.log10() + constant;
                let ours = luminosity(mass, AGE).log10();
                assert!((ours - eker).abs() < 0.19, "{mass}: {ours} against {eker}");
            }
        }
    }
}
