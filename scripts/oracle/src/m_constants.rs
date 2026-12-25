//! `constants.tsv` — every public scalar `f64` const of kimiya 1.2.0, class A.
//!
//! One row per constant, `const A s:<module>::<NAME> f:<bits>`. The list is shared with the
//! `src/constants.cyr` generator (`t_constants::all`), so the two can't drift apart. The rows
//! pin the physical constants in `src/constants.cyr` and the module data constants in their
//! module's generated data file (M2a: phase, gas; M4b: inorganic). None is pending since M4b.
//! The Coulomb constant's row is noted with the port's value, CODATA 2022's (ADR 0002 #42).

use crate::t_constants;
use crate::tsv::{Class, Module, f, s, tokens_note};

pub fn emit() -> Module {
    let mut m = Module::new("constants");
    for c in t_constants::all() {
        let port = c.port_value();
        if port.to_bits() == c.value.to_bits() {
            m.row("const", Class::A, &[s(c.path())], &[f(c.value)]);
        } else {
            let note = format!("ADR 0002 #42: the port has CODATA 2022's Coulomb constant {}", tokens_note(&[f(port)]));
            m.row_noted("const", Class::A, &[s(c.path())], &[f(c.value)], &note);
        }
    }
    m
}
