# Linear-Tree Boosting in MILP

```mermaid
flowchart LR
    subgraph MODEL["Model · one split shown"]
        direction TB
        X["Input x"] --> S{"xⱼ ≤ t?"}
        S -->|Yes| L["Leaf L · bₗ + aₗᵀx"]
        S -->|No| R["Leaf R · bᵣ + aᵣᵀx"]
        L --> T["Tree output hₘ"]
        R --> T
        T --> F["Prediction · base + Σₘ ηαₘhₘ"]
    end

    subgraph MILP["MILP encoding"]
        direction TB
        Z["Select one leaf per tree"] --> P["Enforce its path inequalities"]
        Z --> A["Set hₘ to its affine prediction"]
        P --> O["Combine tree outputs linearly"]
        A --> O
    end

    MODEL --> MILP
```

**Training.** Each tree fits the current residuals with sample weights and ridge regression in its leaves.

**Why it fits MILP.** Binary leaf selectors sum to one per tree. Indicator constraints or valid big-M bounds enforce the chosen path and affine prediction. The fitted tree weights $\eta\alpha_m$ are constants, so the ensemble sum is linear.

**Exact routing.** On an integer grid, $k\le q$ and $k\ge q+1$ cover both branches exactly. A jump at a continuous split generally prevents an exact standard MILP encoding.

---

## Gradient Boosting with Linear Trees

```mermaid
flowchart LR
    X["Input x"] --> T1["Linear tree 1"]
    X --> T2["Linear tree 2"]
    X --> TM["Linear tree M"]
    T1 --> SUM["Add weighted tree predictions"]
    T2 --> SUM
    TM --> SUM
    B["Base prediction"] --> SUM
    SUM --> F["Boosted prediction F(x)"]
```

**Training.** Each new tree fits the residuals left by the current ensemble.

**Prediction.** Every tree sees the same input $x$. Its prediction $h_m(x)$ is multiplied by the learning rate $\eta$ and its stage weight $\alpha_m$.

$$F(x) = \mathrm{base} + \sum_{m=1}^{M} \eta\alpha_m h_m(x)$$
