//! How much starlight leaves a planet with liquid water.
//!
//! Kopparapu et al. (2014), ApJL 787, L29, equation 4 and table 1. The limits are for planets with an
//! atmosphere of nitrogen, carbon dioxide and water, around main-sequence stars.

/// Surface temperatures of the stars the fits cover, in K. Outside them the nearest end is used,
/// which is an extrapolation: 2,600 K is about type M8, and 7,200 K about F0.
const FITTED: (f64, f64) = (2600.0, 7200.0);

/// Starlight at the limit around the Sun, in units of what Earth gets, and four coefficients.
type Limit = [f64; 5];

/// Beyond this the oceans boil away, for planets of 0.1, 1 and 5 Earth masses.
const RUNAWAY_GREENHOUSE: [(f64, Limit); 3] = [
    (0.1, [0.99, 1.209e-4, 1.404e-8, -7.418e-12, -1.713e-15]),
    (1.0, [1.107, 1.332e-4, 1.58e-8, -8.308e-12, -1.931e-15]),
    (5.0, [1.188, 1.433e-4, 1.707e-8, -8.968e-12, -2.084e-15]),
];

/// Below this no amount of carbon dioxide keeps water liquid, in the paper's atmospheres. The mass of the
/// planet hardly matters.
const MAXIMUM_GREENHOUSE: Limit = [0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16];

fn flux(limit: &Limit, star_temp: f64) -> f64 {
    let t = star_temp.clamp(FITTED.0, FITTED.1) - 5780.0;
    limit.iter().rev().fold(0.0, |sum, c| sum * t + c)
}

/// The starlight, in units of what Earth gets, above which a planet's oceans boil away. The star's
/// surface temperature is in K. Between the three masses modelled the limit is interpolated in the
/// logarithm of the mass; lighter and heavier planets take the nearest one.
///
/// The fit is for stars of 2,600 to 7,200 K. Cooler and hotter ones get the value at the nearest end,
/// which is an extrapolation.
pub fn runaway_greenhouse_flux(star_temp: f64, earth_masses: f64) -> f64 {
    let [low, mid, high] = &RUNAWAY_GREENHOUSE;
    let (from, to) = if earth_masses < mid.0 {
        (low, mid)
    } else {
        (mid, high)
    };
    let share = ((earth_masses / from.0).ln() / (to.0 / from.0).ln()).clamp(0.0, 1.0);
    let (from, to) = (flux(&from.1, star_temp), flux(&to.1, star_temp));
    from + share * (to - from)
}

/// The starlight, in units of what Earth gets, below which water freezes even with
/// the best greenhouse carbon dioxide can give. Other gases, such as hydrogen, could do more and are not
/// covered. The same range of stars holds as for `runaway_greenhouse_flux`.
pub fn maximum_greenhouse_flux(star_temp: f64) -> f64 {
    flux(&MAXIMUM_GREENHOUSE, star_temp)
}

/// Inner and outer edge in AU of the habitable zone for a planet of one Earth mass, around a star of
/// this luminosity in solar units and surface temperature in K. An extrapolation outside 2,600 to 7,200 K.
pub fn habitable_zone(luminosity: f64, star_temp: f64) -> (f64, f64) {
    (
        (luminosity / runaway_greenhouse_flux(star_temp, 1.0)).sqrt(),
        (luminosity / maximum_greenhouse_flux(star_temp)).sqrt(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_suns_zone_holds_earth_and_mars_but_not_venus() {
        let (inner, outer) = habitable_zone(1.0, 5780.0);
        assert!((inner - 0.95).abs() < 0.005, "{inner}");
        assert!((outer - 1.676).abs() < 0.005, "{outer}");
    }

    /// Worked out from table 1 apart from this code, term by term.
    #[test]
    fn every_term_of_the_fits_counts() {
        for (star, mass, inner, outer) in [
            (3000.0, 0.1, 0.819466, 0.232979),
            (3000.0, 1.0, 0.921975, 0.232979),
            (3000.0, 5.0, 0.989753, 0.232979),
            (7000.0, 1.0, 1.273657, 0.426771),
        ] {
            assert!((runaway_greenhouse_flux(star, mass) - inner).abs() < 1e-6);
            assert!((maximum_greenhouse_flux(star) - outer).abs() < 1e-6);
        }
    }

    #[test]
    fn red_light_warms_more_and_heavy_planets_stand_more() {
        let earth = |t| runaway_greenhouse_flux(t, 1.0);
        assert!(earth(3000.0) < earth(5780.0) && earth(5780.0) < earth(7000.0));
        let around_sun = |m| runaway_greenhouse_flux(5780.0, m);
        for (mass, limit) in [
            (0.01, 0.99),
            (0.1, 0.99),
            (1.0, 1.107),
            (5.0, 1.188),
            (50.0, 1.188),
        ] {
            assert!((around_sun(mass) - limit).abs() < 1e-9, "{mass}");
        }
        assert!((0.99..1.107).contains(&around_sun(0.3)));
    }

    #[test]
    fn stars_outside_the_fits_take_the_nearest() {
        assert_eq!(habitable_zone(1.0, 45_000.0), habitable_zone(1.0, 7200.0));
        assert_eq!(habitable_zone(1.0, 400.0), habitable_zone(1.0, 2600.0));
    }
}
