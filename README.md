# accretionary

Generates planetary systems from a seed and a star: orbits, planets, moons and rings, with sizes,
temperatures, air, water and ice.

**accretionary exists to update the science.** It is the successor to our work on
**[LeonidGrr/accrete](https://github.com/LeonidGrr/accrete)**, the Rust crate we used to send pull
requests to. accrete reimplements StarGen and the programs before it in Rust. accretionary starts
from that code and moves on: it replaces formulas from the 1960s to 1980s with current published
ones.

- **Want the classic StarGen-style generator?** Use [accrete](https://github.com/LeonidGrr/accrete).
- **Want planets that follow current research?** Use this one. Each formula should name a published
  source or say plainly that it is a rule of thumb. It does not try to give the same planets as
  accrete or StarGen.

## Where it comes from

accretionary forked from accrete 0.2.3 by Leonid Grebenshchikov, and keeps its git history and MIT
license. accrete is itself a port of a line of programs that began with Stephen Dole's 1969 model
and grew through Fogg, Burdick (Starform) and Burrows (StarGen). Those C programs have terms of
their own, so none of their code is copied here.

## Status

The engine started as accrete's, with the corrections below. Its formulas are being replaced one pull
request at a time. Replaced so far:

| What | Source |
|---|---|
| Light and size of stars and brown dwarfs | Pecaut and Mamajek 2013 (table version 2022.04.16); Burrows et al. 2001; Baraffe et al. 2015 for young small ones |
| Habitable zone | Kopparapu et al. 2014 |
| Orbits of stars that lost mass | they widen in proportion, for a slow and even loss: Veras et al. 2011. Tides from a giant are left out |
| Planets swallowed by their star | those whose orbit reaches the surface it has now. A larger size it had before is not known here: Villaver et al. 2014 |
| Size of solid bodies | Fortney, Marley and Barnes 2007, table 1 |
| Size of giants | Fortney, Marley and Barnes 2007, table 4; Thorngren et al. 2016 for their cores |
| Size of bodies as heavy as a star | that of a star, from the table above |
| Size of smaller planets with gas | Müller et al. 2024 |
| Which rocky bodies have air | Berta-Thompson et al. 2026, after Zahnle and Catling 2017 |
| Temperature under an atmosphere | Robinson and Catling 2012; Kopparapu et al. 2014 for where oceans boil or freeze |
| Hottest and coldest of the year | Williams and Kasting 1997 with air; without it, only day and night: ground in balance with its starlight that cools at night |
| Heat from inside giants | Li et al. 2018 for Jupiter; scaled by mass, which is a rule of thumb |
| Spin-orbit resonances, as Mercury's | Makarov 2012 for Mercury, used for every rocky body |
| Slowing by tides | Barnes 2017; Lainey et al. 2009 for Jupiter |
| How far out a moon can be | Rosario-Franco et al. 2020 |
| Which rocky worlds have active volcanoes | Unterborn et al. 2022, for crusts of one piece from 1 Earth up; smaller ones are scaled by size. That plates move on every world with seas, and that volcanoes then never stop, is assumed |
| Which bodies have a magnetic field | every giant, and rocky worlds with moving plates by Gaidos et al. 2010. Others up to 1.5 Earths have one when young, a rule of thumb after Mars |
| Where moons break up into rings | Roche 1849, for a fluid moon. That it breaks up all at once, into a ring at that distance, is a simplification |
| How rings spread and empty with age | Crida and Charnoz 2012, Salmon et al. 2010. The small moons this makes are left out |
| Tilt | every direction equally likely: Kokubo and Ida 2007; Miguel and Brunini 2010. An extrapolation for giants |

No source, rules of thumb: how much day and night differ under air, how near rings come to their planet, and how much gas and water a world has.
Not replaced yet: how planets form, which is still Dole's model of 1969. It gives gas to
fewer planets of 5 to 17 Earth masses than those seen in transit seem to have, and makes none in the habitable zones of the smallest stars.

| Different from accrete 0.2.3 | |
|---|---|
| Bodies without air, moons and gas giants | have a temperature |
| Very hot stars and rogue bodies | give finite, positive values |
| Rounding to 10 decimals | gone. In solar masses it turned most small bodies into nothing |
| Semi-minor axis `b` | updated when bodies merge |
| `events_log` | off unless you set it |
| JavaScript bindings | behind the `wasm` feature, with no prebuilt package |
| `wee_alloc` | removed; it is no longer maintained |

## Use

```rust
use accretionary::Accrete;

let mut accrete = Accrete::new(123);
accrete.stellar_mass = 0.9;
let system = accrete.planetary_system();
assert!(!system.planets.is_empty());
```

The same seed and settings give the same system. `Accrete::planet()` makes one planet from
`planet_a`, `planet_e` and `planet_mass`, which is in solar masses; `set_planet_earth_masses` takes
Earths. The settings are described on `Accrete`. A star that cannot exist, such as one with a negative age,
is a panic; `PrimaryStar::try_observed` gives an error instead.

Systems saved with serde before `ice_share` and `nitrogen_share` were added to `Planetesimal`, `initial_mass` was added to `PrimaryStar`, or `tectonic_activity` became `volcanic_activity`, cannot be loaded. The last two do not mean the same, so do not copy one into the other: whether an old planet has volcanoes is not known. Make them again from
their seed, which gives other planets.

```bash
cargo run --example system -- 123 0.9   # print a system
scripts/check.sh                        # format, lints, tests, docs
GENERATE_FIXTURES=true cargo test       # rewrite the stored systems after a deliberate change
```

## Changing the science

Every science change is a pull request of its own, so it can be reviewed. It names the source and its
range of validity, says what is a rule of thumb, and shows Venus, Earth, Mars and Jupiter before and
after.

## Sources of the model

- Dole, S. H. (1969), *Formation of Planetary Systems by Aggregation: A Computer Simulation*, RAND P-4226
- Dole, S. H. (1964), *Habitable Planets for Man*
- Isaacman, R. and Sagan, C. (1977), *Computer simulations of planetary accretion dynamics*, Icarus 31, 510
- Fogg, M. J. (1985), *Extra-solar planetary systems: a microcomputer simulation*, JBIS 38, 501

accrete's own acknowledgements also name Ian Burrell, Carl Burke, Zakski, Tmanderson, Kbingman and
Calebrob6.
