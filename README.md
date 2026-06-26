# Mini Pole Placement & Observer

A collection of **from-scratch, zero-dependency C implementations** of pole placement (eigenvalue assignment) and state observer design theory for linear control systems. Each module maps to MIT (and other top-tier university) courses, translating textbook equations into runnable C code that illuminates the duality between controllability and observability, the separation principle, and modern observer-based control synthesis.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-duality-theory](mini-duality-theory/) | Controllability–observability duality, duality of Gramians, structural correspondence between control and estimation | MIT 6.241J, MIT 16.30 |
| [mini-full-order-observer](mini-full-order-observer/) | Full-order Luenberger observer, error dynamics, Lyapunov convergence analysis, robustness to modeling errors | MIT 6.241J, Stanford AA 203 |
| [mini-luenberger-observer](mini-luenberger-observer/) | Luenberger state observer (continuous-time), discrete-time observer, sampled-data digital implementation, canonical applications | MIT 6.241J, MIT 16.31 |
| [mini-observer-based-control](mini-observer-based-control/) | Observer-based output feedback control, equivalent feedback compensator, loop transfer recovery (LTR), integral action observers | MIT 6.241J, Stanford ENGR 205 |
| [mini-pole-placement-mimo](mini-pole-placement-mimo/) | MIMO pole placement, eigenstructure assignment, Lyapunov equation methods, multi-input eigenvalue assignment algorithms | MIT 6.241J, MIT 16.31 |
| [mini-pole-placement-siso](mini-pole-placement-siso/) | SISO pole placement (eigenvalue assignment), Ackermann formula, Bass–Gura method, controllable canonical form | MIT 6.241J, MIT 16.30 |
| [mini-reduced-order-observer](mini-reduced-order-observer/) | Reduced-order Luenberger observer, observer gain design, error dynamics analysis, minimal-order state estimation | MIT 6.241J, Stanford AA 203 |
| [mini-separation-principle](mini-separation-principle/) | Separation principle proof and verification, dynamic compensator analysis, eigenvalue decomposition, compensator transfer function | MIT 6.241J, MIT 16.31 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every sub-module includes `docs/` with course-alignment notes and derivations
- **From duality to synthesis** — progressive layout from theoretical foundations (duality, separation principle) to engineering synthesis (pole placement, observer-based control)

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-duality-theory
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-pole-placement-observer/
├── mini-duality-theory/         # Controllability–observability duality theory
├── mini-full-order-observer/    # Full-order Luenberger observer with error dynamics
├── mini-luenberger-observer/    # Continuous & discrete-time Luenberger observer
├── mini-observer-based-control/ # Observer-based output feedback control synthesis
├── mini-pole-placement-mimo/    # MIMO eigenvalue assignment algorithms
├── mini-pole-placement-siso/    # SISO pole placement (Ackermann, Bass–Gura)
├── mini-reduced-order-observer/ # Reduced-order state observer design
└── mini-separation-principle/   # Separation principle & compensator analysis
```

## License

MIT
