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
flowchart TB
    X(["Same input x"])

    subgraph T1["Linear tree 1"]
        S1{"x₁ ≤ t₁?"} -->|Yes| L1["✿ h₁(x)"]
        S1 -. No .-> U1["Other leaf"]
    end

    subgraph T2["Linear tree 2"]
        S2{"x₂ ≤ t₂?"} -. Yes .-> U2["Other leaf"]
        S2 -->|No| L2["✿ h₂(x)"]
    end

    subgraph T3["Linear tree 3"]
        S3{"x₃ ≤ t₃?"} -->|Yes| L3["✿ h₃(x)"]
        S3 -. No .-> U3["Other leaf"]
    end

    X --> T1
    X --> T2
    X --> T3
    L1 -->|"× ηα₁"| SUM(["Σ · Add to base"])
    L2 -->|"× ηα₂"| SUM
    L3 -->|"× ηα₃"| SUM
    SUM --> F["Boosted prediction F(x)"]

    classDef input fill:#EFF6FF,stroke:#2563EB,color:#1E3A8A,stroke-width:2px;
    classDef split fill:#FFFFFF,stroke:#8997AD,color:#18243A;
    classDef inactive fill:#F8FAFC,stroke:#CBD5E1,color:#475569,stroke-dasharray:4 3;
    classDef rose fill:#FCE7F3,stroke:#BE185D,color:#831843,stroke-width:2px;
    classDef teal fill:#CCFBF1,stroke:#0F766E,color:#134E4A,stroke-width:2px;
    classDef violet fill:#EDE9FE,stroke:#6D28D9,color:#4C1D95,stroke-width:2px;
    classDef total fill:#172554,stroke:#172554,color:#FFFFFF,stroke-width:2px;

    class X,SUM input;
    class S1,S2,S3 split;
    class U1,U2,U3 inactive;
    class L1 rose;
    class L2 teal;
    class L3 violet;
    class F total;
    style T1 fill:#FFF5FA,stroke:#F9A8D4,color:#831843;
    style T2 fill:#F0FDFA,stroke:#5EEAD4,color:#134E4A;
    style T3 fill:#F5F3FF,stroke:#C4B5FD,color:#4C1D95;
    linkStyle 0,9 stroke:#BE185D,stroke-width:2px;
    linkStyle 3,10 stroke:#0F766E,stroke-width:2px;
    linkStyle 4,11 stroke:#6D28D9,stroke-width:2px;
```

**Training.** Each new tree fits the residuals left by the current ensemble.

**Prediction.** Each flower marks the selected affine leaf. Scale its output by the learning rate $\eta$ and stage weight $\alpha_m$, then add it to the base prediction.

$$F(x) = \mathrm{base} + \sum_{m=1}^{M} \eta\alpha_m h_m(x)$$
