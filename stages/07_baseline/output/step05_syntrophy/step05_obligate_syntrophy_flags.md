# Stage 7 — Step 7.5: Obligate-Syntrophy Benchmark (`7` Active Donors + `ckl` Ref)

- **Generated (UTC):** `2026-12-31T19:25:38Z` | **Trace cap in pure syntrophy tests:** `L-Cys/SO₄/Fe³⁺ = -0.001` (prevents bulk trace fermentation masking).
- **Note:** Standard FBA allows `H₂`/formate export without enforcing `ΔG′ < 0` (`pH₂ < 10 Pa`); Stage `8.4` (`eQuilibrator`) enforces thermodynamic feasibility!

| Code | Substrate (`lb`) | `μ` w/ EA | `μ` w/ `H₂/For` | `μ` w/ `DIET e⁻` | `μ` **NO sink** | `μ` mono-ctrl | Sink-Dep? | Step 7.5 Flag |
|---|---|---:|---:|---:|---:|---:|---|---|
| `sfu` | `propionate (-0.375)` | `0.00472` | `0.00472` | `0.00248` | **`0.00005`** | `0.08990` | **`YES`** | `OBLIGATE_SYNTROPH (on propionate)` |
| `swo` | `butyrate (-0.708)` | `NA` | `0.00128` | `NA` | **`0.00001`** | `NA` | **`YES`** | `STRICT_OBLIGATE_SYNTROPH` |
| `sat` | `butyrate (-1.0)` | `NA` | `0.00232` | `0.00158` | **`0.00003`** | `0.00182` | **`YES`** | `STRICT_OBLIGATE_SYNTROPH` |
| `pth` | `propionate (-0.5)` | `NA` | `0.00139` | `NA` | **`0.00002`** | `0.06721` | **`YES`** | `OBLIGATE_SYNTROPH (Pool B, 55C)` |
| `gme` | `ethanol (-5.0)` | `0.06385` | `0.00000` | `0.06385` | **`0.00000`** | `NA` | **`YES`** | `OBLIGATE_RESPIRER / DIET_DONOR` |
| `gsu` | `acetate (-1.1)` | `0.24859` | `0.00166` | `0.00130` | **`0.00003`** | `NA` | **`YES`** | `OBLIGATE_RESPIRER / DIET_PARTNER` |
| `dpr` | `propionate (-1.0)` | `0.00646` | `0.00646` | `0.00188` | **`0.00004`** | `NA` | **`YES`** | `FACULTATIVE_SYNTROPH / SRB` |
| `ckl` | `ethanol+acetate (REF)` | `NA` | `NA` | `NA` | **`NOT_RUN`** | `NA` | **`NO (WB ref)`** | `NOT_A_SYNTROPH (EXCLUDED_STAGE_4_V2)` |
