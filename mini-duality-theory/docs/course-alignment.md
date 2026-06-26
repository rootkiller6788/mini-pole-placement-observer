# Course Alignment — Duality Theory

## Nine-School Curriculum Mapping

| School | Course | Relevant Chapters | Duality Coverage |
|--------|--------|-------------------|------------------|
| **MIT** | 6.241 Dynamic Systems & Control | Ch. 15-18 (State feedback, Observers) | LQR/Kalman duality, Separation |
| **MIT** | 6.245 Multivariable Control | Ch. 5-7 (LQG, H2/H∞) | ARE duality, LTR |
| **Stanford** | ENGR207B Linear Control Systems | Ch. 8 (Observers), Ch. 10 (LQR) | Pole placement duality |
| **Stanford** | ENGR210B Robust Control | Ch. 4 (LQG/LTR) | Loop transfer recovery duality |
| **Berkeley** | ME232 Advanced Control | Ch. 4-6 (State estimation) | Controllability/observability duality |
| **Caltech** | CDS 212 Robust Control | Ch. 3 (Riccati equations) | ARE/FARE duality |
| **ETH** | 151-0555 Linear System Theory | Ch. 5 (Realization theory) | Balanced realization, Gramian duality |
| **Cambridge** | 3F2 Systems & Control | Ch. 3-4 (State-space methods) | Observer design via duality |
| **Georgia Tech** | ECE 6550 Nonlinear Control | Ch. 9 (Observers) | Nonlinear duality concepts |
| **清华** | 现代控制理论 | Ch. 4-5 (能控/能观, 观测器) | 对偶原理, 分离定理 |

## Key Textbook References

| Textbook | Author | Chapters |
|----------|--------|----------|
| Linear System Theory and Design | Chen (1999) | Ch. 5 (Controllability/Observability) |
| Linear Systems | Kailath (1980) | Ch. 2 (State-space), Ch. 7 (Quadratic) |
| Optimal Control | Anderson & Moore (1989) | Ch. 3 (LQR), Ch. 8 (Kalman) |
| Linear Optimal Control | Kwakernaak & Sivan (1972) | Ch. 5 (Separation Principle) |
| Multivariable Feedback Design | Maciejowski (1989) | Ch. 4 (LQG), Ch. 7 (Robustness) |

## Duality as a Unifying Theme
The duality principle appears in every major control textbook as a central organizing concept:
- Kalman (1960): Original duality theorem
- Luenberger (1964, 1971): Observer theory (dual of controller)
- Wonham (1968): Separation theorem (relies on duality)
- Doyle & Stein (1979): LQG/LTR (duality for robustness recovery)
- Moore (1981): Balanced realization (Gramian duality)
