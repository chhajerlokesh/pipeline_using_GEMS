# KEGG-to-DIET comparison | Evidence for the manuscript

**Conclusion.** The current workflow preserves the older project's broad KEGG signal. It adds simulated community outcomes. The earlier analysis supplies no comparable methane time series, reactor measurements or consortium yield benchmark, so no production improvement relative to it can be calculated.

[GitHub source at the exact commit](https://github.com/gautammadhavi/KEGG_to_DIET_Consortium/tree/9b41e350cbec6ba14a590a9127be1bee44288461/Code_Projectwork) · [Original notebook](https://github.com/gautammadhavi/KEGG_to_DIET_Consortium/blob/9b41e350cbec6ba14a590a9127be1bee44288461/Code_Projectwork/KEGG_Code/org_analysis.ipynb) · [Local provenance](../../raw-data/SOURCE_PROVENANCE.txt)

## Verification

| Question | Result |
|---|---|
| Did the inherited inputs change? | 30/30 byte-identical SHA-256 pairs, including 27 assemblies, enzyme list, organism-code list and workbook. The later kinetic workbook is separate. |
| Are the KO sets identical? | No. Across 27 matched labels, 38,172 organism–KO pairs were shared, 270 were older-only and 219 current-only. Median per-organism Jaccard similarity was 98.718%, range 98.146–99.258%. |
| Can the old enrichment tables be reproduced? | Yes. The overlap count and adjusted probability matched in 9,531/9,531 cells, across 353 pathways × 27 organisms. |
| Does the same analysis agree on the newer inputs? | Of 9,531 decisions, 9,515 agreed (99.83%). Of the positive calls, 787 were shared, one was lost and 15 were gained. Positive-set Jaccard = 787/803 = 98.01%. |
| Does methane pathway enrichment change? | At q ≤ 0.05 for map00680, both versions gave the same 12 positive and 15 negative calls. The same 12 have complete current Stage 2 M4 marker scores. |
| Are broad similarity patterns preserved? | Across 351 unique organism pairs, correlation of old vs current Jaccard distances was 0.999973. Pairwise distances share organisms and are not independent observations. |
| Can yield improvement be estimated? | No older commensurate endpoint was found. The current Stage 11 pair controls are internal simulated comparators. |

## Methods and interpretation

I read the pinned ZIP without running upstream code. I reconstructed the historical organism sets from the seven gene files, retaining only the first occurrence of each name in notebook order. Pseudomonas putida appeared in two groups. I paired the 27 labels to the project's canonical codes, retaining legacy spelling in the [crosswalk](organism_crosswalk.tsv). The six same-species/different-strain annotations remain flagged. The comparison checks the old KO lists against the Stage 2 KEGG mapper, not against a fresh genome annotation. Input identity does not establish that all assignments match the exact sequenced strain. The source of individual KO changes is unresolved.

The old background was the union of 5,824 KO IDs. I used its archived KO-to-pathway mapping and the upper hypergeometric tail, equivalent to the one-sided Fisher test used in the notebook. Benjamini–Hochberg adjustment was applied within each organism across 353 pathways. Historical counts match exactly and q-values agree to relative tolerance 1e−7 with absolute floor 1e−60. For a controlled reanalysis I held the old mapping and background fixed, excluding 160 current organism–KO memberships absent from that background. This is a new sensitivity comparison, not a native Stage 2 output. Counts here are before the notebook's pathway whitelist and minimum overlap filter. Do not compare them directly with the filtered summary or equate changed calls with better accuracy.

M4 and map00680 overlap in annotations but describe different concepts. The map covers methane metabolism broadly. M4 is a marker-based module. Their agreement on a shared dataset does not demonstrate hydrogenotrophic growth, methane production, syntrophy, electron-transfer mechanism or predictive accuracy.

## Correction to the ordination result

The first two legacy eigenvalues were reproduced as 2.75192145 and 0.79321610. Reconstructed two-dimensional pair distances agreed with the archived coordinates to within 8 × 10⁻¹⁶. The notebook truncates the eigenvalues before computing the variance denominator. Its 77.63% and 22.37% therefore describe shares within the two plotted axes. For each axis use 100 × λᵢ / Σ(positive λ). The corrected legacy percentages are 45.00% and 12.97% (57.97% together). Applying the same analysis to current KO sets gives 45.06% and 13.00% (58.06% together). The published whole-matrix distance correlation of 0.8940 is reproducible. Using only unique off-diagonal pairs gives 0.9268. These are distinct from the old-vs-current distance correlation.

The legacy notebook's reported group-centroid angles include 61.05°, 48.93° and 12.12° for the three oxidizer-group contrasts. These do not support a blanket claim of orthogonality, and a projected angle cannot establish minimal competition or quorum-sensing-mediated cooperation. The upstream outcome note describes an expectation, not an experimental endpoint.

## Suggested manuscript wording

“We independently reproduced the archived KEGG enrichment counts and adjusted probabilities for 27 organisms across 353 pathways. Under a fixed historical background, the updated annotation sets retained 787 of 788 previously significant pathway calls and added 15. Methane-metabolism enrichment classifications were concordant for all 27 organisms. This comparison evaluates annotation consistency. Methane production was assessed separately using simulated reference pairs because the earlier repository did not report comparable production outcomes.”

## Reproduce

Download the [pinned source archive](https://codeload.github.com/gautammadhavi/KEGG_to_DIET_Consortium/zip/9b41e350cbec6ba14a590a9127be1bee44288461). From the current project root, run the following with NumPy and SciPy installed. The script reads ZIP members in memory and writes comparison tables only.

```sh
python analysis/legacy_comparison/compare.py /path/to/archive.zip
```

[Input hashes](input_hashes.tsv) · [Changed calls](changed_pathways.tsv) · [Raw numerical summary](results.txt) · [Comparison code](compare.py)
