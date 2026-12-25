# Core Rule: Modules Are Many-to-Many (Verbatim)

Source: DIET-SynCom pipeline v3, page 1 (*Definitions used from Stage 2 onward*). Reused in **Stage 2, Stage 4, Stage 9, and Gate 2**.

> **Recorded threshold choice:** partial-carrier threshold `0.67` (`0.67 ≤ s < 1` kept, flagged, never rounded up).

- Each module m (M1–M7) has a required marker set Rm fixed in Stage 0. Where the reaction data lists an alternative enzyme, either one satisfies the marker.
- The capability score s(i,m) of genome i is the fraction of Rm found, with a locus tag for each hit.
- The carrier set Cm holds every strain with s = 1 (full carrier). Strains with 0.67 ≤ s < 1 are partial carriers: kept, flagged, never rounded up†. This threshold is a choice to record.
- One strain can sit in several carrier sets (for example M1 and M6a), and one carrier set can hold many strains.
- A consortium K of 2–5 strains covers module m if at least one member is in Cm. Its redundancy rm(K) is the number of members in Cm.
- Membership test (replaces the v2 uniqueness rule): a member stays if its leave-one-out contribution Δi = CCI(K) − CCI(K∖{i}) is positive. A second carrier of the same module passes when its removal lowers growth, stability or robustness, for example by adding a different substrate range, temperature tolerance or H2 affinity. A second carrier that adds only cost is dropped.
