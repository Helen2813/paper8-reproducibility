# Methods and checks

## Data provenance and overlap

The 254 rows of samples.tsv give GSM, series, batch, Cook split, binary case indicator (1 for endometriosis), digest of the decompressed CEL, digest of the intensity vector and CEL format. Roles and labels are fixed inputs from the revision crosswalk. No labels are inferred from clinical text during the run. Blank model fields mark arrays outside the Cook roster. Series-matrix files are checked as source records. Expression features come from CELs.

Hash the MEAN values in cell order using little-endian float32. Enumerate pairs with equal ordered intensity digests. The 48 pairs comprise 26 file-identical pairs and 22 further intensity matches. Seven groups each contain three records of the same scan. The series pair counts are 26 for GSE6364/GSE51981, 15 for GSE6364/GSE4888 and 7 for GSE4888/GSE51981. Matches involve 34 of 37 test arrays. These checks establish measurement overlap. They cannot establish participant identity or rule out further overlap, especially across platforms. GSE25628 contributes only to the provenance screen.

## Models

RMA runs separately on all 27, 37, 148 and 20 GPL570 arrays in GSE4888, GSE6364, GSE51981 and GSE29981 (batches 1 to 4). We retain 15, 37, 144 and 20 respectively. The 37 in batch 2 are always tested, with 21 cases and 16 controls. Removing training arrays that match a test CEL file leaves 153 of 179. Removing all matching intensity profiles leaves 138. The 153 set still contains 15 shared scans. The MAS5 sensitivity set of 133 also omits GSM1256746, GSM742069, GSM742079, GSM742070 and GSM742080.

The fixed mapping reproduces the original probe-key convention, including Python rstrip('_at'), and retains 44,341 rows with 22,337 distinct symbols. The panel of 270 genes spans 541 mapped rows. RMA values are averaged by gene after any batch adjustment. ComBat with OUTCOME deliberately passes the test diagnoses into the design. NO_OUTCOME uses no diagnosis covariate, but joint adjustment still uses the test profiles. Reference 1 is absent after scan exclusion. Reference 3 and the pooled option remain available. Three RMA baselines and 16 ComBat layouts each use two penalty settings for 38 fits. The RMA and ComBat reconstructions are audit configurations.

Single-array MAS5 uses log2 signals and fixed probe lists for 270 or 990 genes. Each uses four training sets and two penalty settings for 16 fits. For core270 with transferred penalties the expected AUC values are 0.988095 (179), 0.592262 (153), 0.571429 (138) and 0.562500 (133). Check the confusion counts separately. For example, the 153 fit classifies all 37 as controls at the zero threshold. Controls compare 54,675 probes on each of four arrays with affy::mas5. In the 138 and 133 sets we invert test labels, reverse the test order and add a dummy companion, then compare predictions. This tests the implemented pathway, without addressing earlier feature or parameter selection.

All fits standardize on training arrays and use elastic-net logistic regression with SAGA, seed 42, tolerance 0.0001 and convergence enforced. The archived and transferred configurations reuse C = 0.6552218193440044 and l1_ratio = 0.0675608348364084. The other settings use (3, 0.8) in the RMA family and (1, 0.5) in MAS5. The iteration limits are 5,000 and 30,000 respectively. The archived setting denotes a converged refit with transferred parameters. It differs from historical coefficients stopped at 100 iterations.

## Interventions and acceptance criteria

In each of four OUTCOME layouts flip one test label, recompute full ComBat and average the adjusted rows. Apply the original fitted training scaler and classifier unchanged. Check 37 affected scores per intervention, totaling 4 x 37 x 37 = 5,476 comparisons. Directed change equals (1 - 2y) times the change in the target score divided by the sample standard deviation of the 37 baseline scores. The reference counts of targets moving toward the substituted diagnosis are 37, 37, 0 and 0 in 179_1, 153_1, 153_3 and 138_3. Corresponding threshold crossings among other scores are 0, 0, 59 and 31 over 1,332 comparisons per layout. Repeated observations are dependent.

Absolute tolerances are 1e-6 for decision scores and empirical ComBat multipliers, 1e-10 for aggregate AUC and balanced accuracy, below 1e-8 for standard MAS5 log2 differences and below 1e-10 for batch versus single scoring. The inversion and reordering check requires zero change. There must be no changes in calls at score >= 0. AUC counts case-control score orderings with half credit for ties. Balanced accuracy is the mean of sensitivity and specificity. Byte hashes of regenerated text tables are additional diagnostics. A matching reconstruction does not recover missing historical byte streams.

## Scope

These scripts cover scan overlap, the specified Cook reconstructions, the MAS5 comparator and single-label perturbations of converged fits. Other analyses, including the Huang reconstructions, date models, panel discovery, 999 fixed-classifier permutations and 3,582 historical refits, are outside this module. The latter historical refits have not been exactly regenerated. The 37 test arrays cannot be treated as 37 independent external observations merely because a computation is reproducible.
