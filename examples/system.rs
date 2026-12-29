//! Prints one planetary system as a table: `cargo run --example system -- [seed] [star mass]`.

use accretionary::Accrete;

fn main() {
    let mut args = std::env::args().skip(1);
    let seed = args
        .next()
        .map_or(1, |s| s.parse().expect("seed: a whole number"));
    let mut accrete = Accrete::new(seed);
    if let Some(mass) = args.next() {
        accrete.stellar_mass = mass.parse().expect("star mass: a number of solar masses");
    }
    let system = accrete.planetary_system();
    let star = &system.primary_star;
    println!(
        "{:?} star, {:.2} solar masses, {:.3} solar luminosities",
        star.spectral_class, star.stellar_mass, star.stellar_luminosity
    );
    println!(
        "{:>9} {:>10} {:>8} {:>7} {:>10} {:>5}",
        "AU", "Earths", "radii", "K", "bar", "moons"
    );
    for p in &system.planets {
        let air = if p.is_gas_giant {
            "giant".into()
        } else {
            format!("{:.3}", p.surface_pressure_bar)
        };
        println!(
            "{:>9.3} {:>10.4} {:>8.2} {:>7.0} {:>10} {:>5}",
            p.a,
            p.earth_masses,
            p.earth_radii,
            p.surface_temp_kelvin,
            air,
            p.moons.len()
        );
    }
}
