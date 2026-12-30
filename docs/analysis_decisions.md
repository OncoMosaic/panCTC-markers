# Rules set or changed after a result had been seen

The rules below were set, or changed, after a result that bears on them had been seen. For each, the result that had been seen is given. The list covers the rules reported in the paper that we identified in the analysis log; it is not a complete search of that log. Three rules were recorded before their results: the use of the 80% and 30% thresholds over the 30 runs (10 integrations, each clustered at three resolutions) to define the classes, the values having served earlier as stability thresholds; the score thresholds of CTCeek 1.2 (99th percentile among the reference PBMCs and platelets); and its acceptance limit (at most 0.1% of the cells of any control data set called supported CTCs).

Read processing and quality control
- Minimum read length after trimming (30 nucleotides): chosen after 15 and 30 had been compared on four test profiles from two data sets.
- Background rule: the rule for single profiles replaced exclusions of whole studies, and its threshold (f ≤ 0.05) was recorded after f had been computed for all profiles aligned with STAR; the value had first been applied the day before to the reference profiles with less than 10% of exonic reads.
- Sequencing depth of the Hydro-Seq profiles, measured as reads assigned to genes: adopted after the quality-control table based on UMIs had been seen.
- Counting on protein-coding gene names for expression, and on all gene names for sequencing depth and copy-number inference: decided after a run on all gene names and partial reruns on protein-coding names, and then after the counts of the same alignments under each annotation had been compared.

Copy number and classes
- Copy-number inference on all gene names: adopted after SCEVAN had called far fewer aneuploid profiles on protein-coding names.
- Copy-number inference on the candidate profiles without the cell-line xenograft profiles: adopted after the calls with and without these profiles had been compared.
- Classes by consensus over 30 runs (10 integrations, each clustered at three resolutions): adopted after single integrations had given different clusters for the same profiles. The number of neighbours and the resolution of the integration shown in the figures were chosen after a grid of settings had been compared; the criterion for the choice had been fixed before the grid.
- High-confidence CTCs defined as the profiles aneuploid by both methods wherever they cluster: set after 11 such profiles had been seen to leave the CTC clusters under the chosen settings.
- Rule for the platelet-rich clusters, and assignment of the profiles that are not CTCs to their more frequent call: set after the first results of the respective steps.
- Genes excluded from the integration features (the genes without a read in the PBMC reference among those counted differently, and the pseudoautosomal genes): a wider exclusion had been planned and was narrowed after it had changed the class of 63 profiles.
- Co-clustered CTCs defined by membership of a CTC cluster, with no sub-clustering of the clusters (membership was later set by the consensus above); no separate mesenchymal-like class: decided after the counts under alternative rules had been reported.
- Patient-derived xenograft CTCs kept with the patients' CTCs, cell-line xenograft CTCs kept as reference only: decided after the group at the bottom of the UMAP had been examined (19 profiles at the time: 10 PDX, 6 colorectal and 3 breast CTCs).

Markers
- Marker rule: the minimum number of CTCs for an origin to be tested (8; earlier 10), the definition of descriptive origins, the exclusion of mitochondrial and pseudoautosomal genes, and the limit on detection in the controls (fewer than 10%) were each set after an earlier version of the candidate list had been seen.
- Genes counted differently between the two count matrices marked and not excluded: decided after the list of these genes had been seen. All rule-meeting genes tested in the external cohort: decided after the number of genes meeting the rule and the cut at 30 had been reported.
- Thresholds for replication in the external cohort: the log holds no entry showing that they were specified in advance.
- Definition of a cell-surface protein (extracellular topological domain or GPI anchor, at any membrane): widened after TM4SF1 and TACSTD2 had lost the mark under a definition restricted to the plasma membrane.
- Species typing of xenograft reads (two differing positions; pooled share of the gene in the cell line or group for profiles without typed reads): revised after the first version of the rule.
- Depletion panel: the rule replaced an earlier selection whose results had been seen; it was fixed before its own results.
- Programme shared by the PDX and colorectal CTCs: the genes were selected again on the final groups, and the library size of the selection was changed after the list under the new library size had been reported.
- Matched-depth comparison: 50 draws with one random seed per gene, adopted after values had been seen to move with the gene list.

Independent test
- Groups, scope and tests were defined before scoring, after earlier versions of the tests (CTCeek 1.1, 14 markers, copy-number calls) had been run on the deposited counts of five of the eight accessions (Methods).
- Library-content measures (Supplementary Fig. 1): the measures shown were reported after a classification rule fixed beforehand had failed to separate the libraries; the rule was not redefined.
