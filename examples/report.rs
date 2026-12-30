//! Compares generated planets with real ones, and sums up many systems. Run it before and after a
//! change to the science: `cargo run --release --example report`.

use accretionary::Accrete;
use std::thread;

/// Name, orbit (AU), eccentricity, mass (Earths), radius (Earths), temperature (K), pressure (bar).
/// Jupiter's temperature is its effective one.
const REAL: [(&str, f64, f64, f64, f64, f64, f64); 6] = [
    ("Mercury", 0.387, 0.206, 0.0553, 0.383, 440.0, 0.0),
    ("Venus", 0.723, 0.007, 0.815, 0.950, 737.0, 92.0),
    ("Earth", 1.0, 0.017, 1.0, 1.0, 288.0, 1.013),
    ("Mars", 1.524, 0.093, 0.107, 0.532, 210.0, 0.006),
    ("Jupiter", 5.203, 0.049, 317.8, 10.97, 124.0, f64::NAN),
    ("Neptune", 30.07, 0.009, 17.15, 3.86, 59.0, f64::NAN),
];

fn median(mut values: Vec<f64>) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}

fn main() {
    println!("Median of 500 seeds, around a star of one solar mass (real value in brackets)\n");
    println!(
        "| | Radius, Earths | Temperature, K | Pressure, bar | Share with air |\n|---|---|---|---|---|"
    );
    for (name, a, e, mass, radius, temp, pressure) in REAL {
        let made: Vec<_> = (0..500)
            .map(|seed| {
                let mut accrete = Accrete::new(seed);
                accrete.stellar_mass = 1.0;
                accrete.planet_a = a;
                accrete.planet_e = e;
                accrete.set_planet_earth_masses(mass);
                accrete.post_accretion_intensity = 0;
                accrete.planet()
            })
            .collect();
        let of = |f: fn(&accretionary::Planetesimal) -> f64| median(made.iter().map(f).collect());
        let air = made.iter().filter(|p| p.surface_pressure_bar > 0.0).count();
        let bar = if made[0].is_gas_giant {
            "giant".into()
        } else {
            format!("{:.3} ({pressure})", of(|p| p.surface_pressure_bar))
        };
        println!(
            "| {name} | {:.2} ({radius}) | {:.0} ({temp}) | {bar} | {}% |",
            of(|p| p.earth_radii),
            of(|p| p.surface_temp_kelvin),
            air * 100 / made.len()
        );
    }

    println!("\n400 systems for each star\n");
    println!(
        "| Star, solar masses | Luminosity | Planets | Giants | Rocky with air | Their median K | 273-323 K with water | Moons | Habitable zone where planets can form |\n|---|---|---|---|---|---|---|---|---|"
    );
    let rows: Vec<_> = [0.1, 0.3, 0.7, 1.0, 1.2, 2.0, 18.0, 60.0]
        .map(|mass| {
            thread::spawn(move || {
                let (mut planets, mut giants, mut moons, mut mild) = (0, 0, 0, 0);
                let mut airy = vec![];
                let (mut light, mut reach) = (0.0, 0.0);
                for seed in 0..400 {
                    let mut accrete = Accrete::new(seed);
                    accrete.stellar_mass = mass;
                    accrete.post_accretion_intensity = 200;
                    let system = accrete.planetary_system();
                    light = system.primary_star.stellar_luminosity;
                    let (inner, outer) = system.primary_star.ecosphere;
                    let from = inner.max(system.planetesimal_inner_bound);
                    let to = outer.min(system.planetesimal_outer_bound);
                    reach = ((to - from) / (outer - inner)).max(0.0) * 100.0;
                    for p in &system.planets {
                        planets += 1;
                        moons += p.moons.len();
                        if p.is_gas_giant {
                            giants += 1;
                        } else if p.surface_pressure_bar > 0.0 {
                            airy.push(p.surface_temp_kelvin);
                            let warm = (273.0..323.0).contains(&p.surface_temp_kelvin);
                            mild += usize::from(warm && p.hydrosphere > 0.1);
                        }
                    }
                }
                let rocky = planets - giants;
                let share = airy.len() * 100 / rocky.max(1);
                let kelvin = match median(airy) {
                    k if k.is_nan() => "-".into(),
                    k => format!("{k:.0}"),
                };
                format!(
                    "| {mass} | {light:.3e} | {planets} | {giants} | {share}% of {rocky} | {kelvin} | {mild} | {moons} | {reach:.0}% |",
                )
            })
        })
        .into_iter()
        .map(|t| t.join().expect("a system panicked"))
        .collect();
    println!("{}", rows.join("\n"));
}
