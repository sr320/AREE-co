# Real-Study Cross-Study Synthesis Report

**Association evidence only; not validated biomarkers.** Cross-study pooling is restricted to comparability-reviewed biological strata with at least two independent BioProjects and two independent replication groups, using `REML` random-effects meta-analysis and shared-control block covariance (`rho = 0.5`).

**Two significance calls.** Pooled p-values and 95% intervals use the Knapp-Hartung t-test on (independent groups - 1) degrees of freedom, with a standard error never below the model-based one. With two or three independent groups that test has almost no power, so `pooled_fdr_lt_0_05` is expected to be zero and is reported for honesty, not ranking. `replicated` counts features where every independent group is significant on its own (max-p conjunction test, Benjamini-Hochberg FDR < 0.05 within the stratum) and all groups share a direction. Replication within a stratum of two BioProjects is evidence of a reproducible association, not of generality.

## Stratum Summary

| stratum_id | n_contrasts | n_bioprojects | n_independent_groups | multi_group_pooled_features | replicated | pooled_fdr_lt_0_05 | median_i2_percent |
| --- | --- | --- | --- | --- | --- | --- | --- |
| acute_heat_response_gill | 4 | 3 | 3 | 22313 | 2 | 0 | 10.07 |
| thermal_protection_poms_disease_resistance | 2 | 2 | 2 | 14906 | 34 | 0 | 0.0 |
| vibrio_challenge_immune_response | 4 | 2 | 2 | 20242 | 224 | 0 | 0.0 |
| oshv1_challenge_immune_response | 2 | 2 | 2 | 14457 | 435 | 0 | 0.0 |
| ocean_acidification_whole_organism | 2 | 2 | 2 | 19179 | 0 | 0 | 0.0 |

## Estimator and Covariance Sensitivity

| stratum_id | method | shared_control_rho | n_replicated | n_pooled_fdr_lt_0_05 | median_i2_percent | pearson_r_vs_primary | jaccard_replicated_vs_primary |
| --- | --- | --- | --- | --- | --- | --- | --- |
| acute_heat_response_gill | reml | 0.5 | 2 | 0 | 10.07 | 1.0 | 1.0 |
| acute_heat_response_gill | dl | 0.5 | 2 | 0 | 12.93 | 0.9993 | 1.0 |
| acute_heat_response_gill | reml | 0.0 | 2 | 0 | 15.12 | 0.99677 | 1.0 |
| acute_heat_response_gill | reml | 0.8 | 2 | 0 | 8.96 | 0.99134 | 1.0 |
| thermal_protection_poms_disease_resistance | reml | 0.5 | 34 | 0 | 0.0 | 1.0 | 1.0 |
| thermal_protection_poms_disease_resistance | dl | 0.5 | 34 | 0 | 0.0 | 1.0 | 1.0 |
| thermal_protection_poms_disease_resistance | reml | 0.0 | 34 | 0 | 0.0 | 1.0 | 1.0 |
| thermal_protection_poms_disease_resistance | reml | 0.8 | 34 | 0 | 0.0 | 1.0 | 1.0 |
| vibrio_challenge_immune_response | reml | 0.5 | 224 | 0 | 0.0 | 1.0 | 1.0 |
| vibrio_challenge_immune_response | dl | 0.5 | 224 | 0 | 0.0 | 1.0 | 1.0 |
| vibrio_challenge_immune_response | reml | 0.0 | 409 | 0 | 11.77 | 0.99655 | 0.5477 |
| vibrio_challenge_immune_response | reml | 0.8 | 160 | 0 | 0.0 | 0.99252 | 0.7067 |
| oshv1_challenge_immune_response | reml | 0.5 | 435 | 0 | 0.0 | 1.0 | 1.0 |
| oshv1_challenge_immune_response | dl | 0.5 | 435 | 0 | 0.0 | 1.0 | 1.0 |
| oshv1_challenge_immune_response | reml | 0.0 | 435 | 0 | 0.0 | 1.0 | 1.0 |
| oshv1_challenge_immune_response | reml | 0.8 | 435 | 0 | 0.0 | 1.0 | 1.0 |
| ocean_acidification_whole_organism | reml | 0.5 | 0 | 0 | 0.0 | 1.0 | 1.0 |
| ocean_acidification_whole_organism | dl | 0.5 | 0 | 0 | 0.0 | 1.0 | 1.0 |
| ocean_acidification_whole_organism | reml | 0.0 | 0 | 0 | 0.0 | 1.0 | 1.0 |
| ocean_acidification_whole_organism | reml | 0.8 | 0 | 0 | 0.0 | 1.0 | 1.0 |

## Acute heat response in gill (`acute_heat_response_gill`)

All four contrasts measure acute elevated-temperature exposure (30-35 C seawater vs ambient) in Crassostrea gigas gill (ctenidium) tissue across adult and juvenile oysters. PRJNA407831 6h and 24h contrasts share 0h gill pools (dependence group PRJNA407831_0h_pools) and are combined via block-covariance GLS before random-effects pooling across the three independent BioProjects.

**Limitations:**
- Excludes CGIG_THERMOTOL_RNASEQ_PRJNA694496 (constitutive larval expression after two generations of artificial selection, not acute heat shock).
- Exposure durations span 2 h to 24 h and temperatures span 30 C to 35 C; residual heterogeneity (I2) reflects exposure-time and population differences.
- Measures transcriptional heat response (stress_response), not individual survival outcomes.

### Top 10 pooled associations (replicated signals first)

| feature_id_standardized | description | n_studies | n_independent_groups | pooled_effect | pooled_ci_low | pooled_ci_high | replication_adjusted_p_value | i2_percent | replicated |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NCBI:GeneID:105343216 | heat shock protein Hsp-16.48/Hsp-16.49 | 4 | 3 | 3.8741219687916204 | 0.3687289963285836 | 7.379514941254657 | 0.02612025357527679 | 85.2413739314844 | True |
| NCBI:GeneID:117691913 | alpha-crystallin A chain-like | 4 | 3 | 3.817507434997346 | 0.011930835213547208 | 7.6230840347811455 | 0.033350998035268295 | 87.73753604204502 | True |
| NCBI:GeneID:105343215 | alpha-crystallin A chain | 4 | 3 | 1.025815548824994 | -0.6574803534238787 | 2.7091114510738667 | 0.4764643736809928 | 89.35419237170875 | False |
| NCBI:GeneID:117690579 | small nucleolar RNA U3 | 4 | 3 | 3.3864723452349925 | -1.7914478351311511 | 8.564392525601136 | 0.4764643736809928 | 94.9877270348933 | False |
| NCBI:GeneID:105322996 | nuclear protein AMMECR1 | 4 | 3 | -1.5076414870281625 | -4.570820177044546 | 1.5555372029882204 | 0.6344325385099474 | 97.37215499435018 | False |
| NCBI:GeneID:105331566 | transcription factor MafK | 4 | 3 | 0.6440612409657424 | 0.4545754110571725 | 0.8335470708743122 | 0.6549456319998118 | 0.0 | False |
| NCBI:GeneID:105340538 | protein hook homolog | 4 | 3 | 1.2668957182634502 | 0.6783486735639802 | 1.85544276296292 | 0.6748459547787085 | 38.507006047252254 | False |
| NCBI:GeneID:105317051 | uncharacterized LOC105317051 | 4 | 3 | 1.0580222619833164 | 0.2473883142498141 | 1.8686562097168187 | 0.999988858966 | 0.0 | False |
| NCBI:GeneID:105317056 | uncharacterized LOC105317056 | 4 | 3 | 0.1967991541781862 | -0.26735795079749913 | 0.6609562591538716 | 0.999988858966 | 92.03555810552821 | False |
| NCBI:GeneID:105317057 | wings apart-like protein homolog | 4 | 3 | 0.10794859346034247 | -0.14384676566397836 | 0.3597439525846633 | 0.999988858966 | 73.17770076452649 | False |

## Warm acclimation protecting against POMS / OsHV-1 (`thermal_protection_poms_disease_resistance`)

Both contrasts compare warm-acclimated oysters (29-30 C) with permissive-temperature controls (21-23 C) in whole-animal tissue from independent BioProjects where warm acclimation demonstrably reduced subsequent OsHV-1/POMS mortality (resilience_associated).

**Limitations:**
- PRJEB86646 sampled spat pools at 0 h pre-cohabitation, whereas PRJNA593309 sampled individual juveniles (n = 5) at 12 h post-cohabitation.
- With k = 2 independent studies, between-study tau2 and I2 have wide uncertainty; concordant direction is more informative than exact pooled magnitude.

### Top 10 pooled associations (replicated signals first)

| feature_id_standardized | description | n_studies | n_independent_groups | pooled_effect | pooled_ci_low | pooled_ci_high | replication_adjusted_p_value | i2_percent | replicated |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NCBI:GeneID:105336969 | uncharacterized LOC105336969 | 2 | 2 | -2.440756592317841 | -9.711968961557789 | 4.830455776922108 | 7.265756641667932e-16 | 88.7301821655655 | True |
| NCBI:GeneID:105327353 | natterin-4-like | 2 | 2 | -2.6045693534759735 | -15.209632985848712 | 10.000494278896765 | 3.7225303005682128e-09 | 93.03477572858438 | True |
| NCBI:GeneID:117684150 | uncharacterized LOC117684150 | 2 | 2 | -2.679621562247572 | -24.773668625855606 | 19.414425501360462 | 8.120192501220674e-08 | 96.35903321127822 | True |
| NCBI:GeneID:105337884 | uncharacterized LOC105337884 | 2 | 2 | -1.4736037896231573 | -10.6191982879651 | 7.671990708718786 | 1.1366555947310719e-05 | 92.41367952089095 | True |
| NCBI:GeneID:105346137 | von Willebrand factor D and EGF domain-containing protein | 2 | 2 | -3.254122362087936 | -23.571581271577166 | 17.063336547401292 | 1.9404219455837562e-05 | 92.20511376418465 | True |
| NCBI:GeneID:136269524 | uncharacterized LOC136269524 | 2 | 2 | -5.179128178944664 | -44.48976813579651 | 34.13151177790718 | 1.9404219455837562e-05 | 94.22254959007374 | True |
| NCBI:GeneID:117681312 | uncharacterized LOC117681312 | 2 | 2 | -2.291130404953499 | -13.08316355028504 | 8.500902740378041 | 3.506067900621686e-05 | 87.36993771789055 | True |
| NCBI:GeneID:117688787 | spidroin-1-like | 2 | 2 | -2.879463276566895 | -7.2467801179089575 | 1.4878535647751674 | 0.00026564204654123025 | 0.0 | True |
| NCBI:GeneID:136272199 | uncharacterized LOC136272199 | 2 | 2 | -3.2017243183399877 | -14.00982575147932 | 7.606377114799345 | 0.00049021988237094 | 76.19006282458461 | True |
| NCBI:GeneID:117680298 | uncharacterized LOC117680298 | 2 | 2 | -2.62097363442398 | -20.726461563284843 | 15.484514294436885 | 0.0007846939194799965 | 94.50833710529078 | True |

## Acute Vibrio challenge immune response (`vibrio_challenge_immune_response`)

Four acute Vibrio challenge contrasts across two independent BioProjects. Within each BioProject, contrasts share a control arm (PRJNA515169_mock_pools and PRJNA852380_controls) and are collapsed via shared-control block covariance before pooling across the two independent studies.

**Limitations:**
- PRJNA515169 assayed whole spat 8 h after intramuscular injection of characterized virulent strains, whereas PRJNA852380 assayed juvenile digestive gland at 12 h and 24 h with unrecorded Vibrio species/route.
- Represents pathogen-challenge response (disease_associated), not survival resistance between families.

### Top 10 pooled associations (replicated signals first)

| feature_id_standardized | description | n_studies | n_independent_groups | pooled_effect | pooled_ci_low | pooled_ci_high | replication_adjusted_p_value | i2_percent | replicated |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NCBI:GeneID:105321376 | EF-hand calcium-binding domain-containing protein 1 | 4 | 2 | 4.13520925766924 | -4.536572196149919 | 12.8069907114884 | 6.001638524567236e-36 | 92.16779462020828 | True |
| NCBI:GeneID:105318026 | tumor necrosis factor receptor superfamily member 11A | 4 | 2 | 3.2563396439324848 | -2.514721310712444 | 9.027400598577414 | 1.855357935407096e-34 | 86.90122767550451 | True |
| NCBI:GeneID:105347306 | myeloid differentiation primary response protein MyD88-like | 4 | 2 | 3.104798189896632 | -5.035582663532072 | 11.245179043325336 | 5.334793180301463e-24 | 90.2453734701197 | True |
| NCBI:GeneID:105334682 | kelch-like protein 24 | 4 | 2 | 1.2582982156817981 | -0.5795632162634865 | 3.0961596476270827 | 3.1408691109042387e-22 | 66.76379178684466 | True |
| NCBI:GeneID:105342241 | hypothetical protein | 3 | 2 | 5.596807383583691 | -7.29994623866766 | 18.49356100583504 | 3.1007587568588083e-21 | 88.25257010809354 | True |
| NCBI:GeneID:105321692 | cytochrome P450 2C31-like | 4 | 2 | 2.339426814090576 | 0.1083193581829498 | 4.570534269998202 | 5.88111825293704e-20 | 45.567072588916325 | True |
| NCBI:GeneID:136276180 | uncharacterized LOC136276180 | 4 | 2 | 1.7200769902054767 | 0.26598197663057555 | 3.174172003780378 | 7.569828849640569e-19 | 0.0 | True |
| NCBI:GeneID:136273331 | scavenger receptor class A member 5-like | 4 | 2 | 2.8015430412835483 | -2.0878991318464455 | 7.690985214413542 | 1.6682275890836125e-16 | 76.4215502067439 | True |
| NCBI:GeneID:117683663 | uncharacterized LOC117683663 | 4 | 2 | 1.0996075292420548 | 0.043091563341874695 | 2.156123495142235 | 9.74335370074868e-16 | 0.0 | True |
| NCBI:GeneID:136273704 | coadhesin-like | 4 | 2 | 3.1312876832498096 | 1.5227387800296057 | 4.739836586470013 | 1.6169633179078016e-14 | 0.0 | True |

## Acute OsHV-1 infection immune response (`oshv1_challenge_immune_response`)

Two independent BioProjects measuring acute whole-animal transcriptional response to OsHV-1 microvariant challenge relative to unchallenged controls in juvenile/spat Pacific oysters.

**Limitations:**
- PRJNA1329250 pools 42 spat libraries across three OsHV-1 strains and two lineages, whereas PRJNA593309 compares n = 6 juveniles (48 h vs 0 h cohabitation at 21 C).
- Reflects active viral infection response (disease_associated), not baseline genetic resistance.

### Top 10 pooled associations (replicated signals first)

| feature_id_standardized | description | n_studies | n_independent_groups | pooled_effect | pooled_ci_low | pooled_ci_high | replication_adjusted_p_value | i2_percent | replicated |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NCBI:GeneID:105345480 | probable ATP-dependent RNA helicase DDX46 | 2 | 2 | 4.026249414702373 | -8.01080768553948 | 16.063306514944223 | 5.291504932204089e-20 | 92.46634168232218 | True |
| NCBI:GeneID:105319712 | interferon-induced helicase C domain-containing protein 1 | 2 | 2 | 3.713020342516565 | -9.85389389367482 | 17.27993457870795 | 8.95749499066158e-19 | 93.53760808417186 | True |
| NCBI:GeneID:105341146 | uncharacterized LOC105341146 | 2 | 2 | 3.077050020767415 | 0.0453933015630672 | 6.108706739971764 | 1.20140916810888e-13 | 0.0 | True |
| NCBI:GeneID:105323546 | 3'-5' exoribonuclease HELZ2 | 2 | 2 | 3.460281798573302 | -4.2008406229245745 | 11.121404220071177 | 2.7213150256881573e-13 | 79.05769366339739 | True |
| NCBI:GeneID:105317843 | uncharacterized LOC105317843 | 2 | 2 | 3.555937743031081 | -3.940956363172076 | 11.052831849234238 | 7.712327278495596e-12 | 70.70466108131001 | True |
| NCBI:GeneID:105337045 | centrosome-associated protein CEP250 | 2 | 2 | 4.205880078465432 | -8.790830164694816 | 17.202590321625678 | 8.12527536608987e-12 | 87.95644174313367 | True |
| NCBI:GeneID:105320376 | uncharacterized LOC105320376 | 2 | 2 | 5.417804788579893 | -8.734078479888076 | 19.569688057047863 | 1.2483997218888348e-11 | 79.85277217773003 | True |
| NCBI:GeneID:105334011 | suppressor of cytokine signaling 2 | 2 | 2 | 3.5068051588148017 | -2.232623783657887 | 9.24623410128749 | 1.2483997218888348e-11 | 55.543357506569336 | True |
| NCBI:GeneID:105343805 | interferon regulatory factor 2 | 2 | 2 | 3.9519234167911823 | -8.529235638507652 | 16.433082472090017 | 1.7132696439651868e-11 | 92.54159311960446 | True |
| NCBI:GeneID:105338367 | interferon-induced protein 44-like | 2 | 2 | 3.4790254606503144 | -8.612250190327337 | 15.570301111627966 | 1.838508638985183e-11 | 87.75756142299595 | True |

## Whole-organism ocean acidification exposure (`ocean_acidification_whole_organism`)

Two independent whole-organism ocean acidification BioProjects unlocked by tank-aware mixed-model reanalysis of PRJNA735889 (~ gametogenesis + condition + (1 | tank)).

**Limitations:**
- PRJNA298285 contrasts larval pools at pH 7.9 vs 8.1 (with unlinked publication), whereas PRJNA735889 contrasts 5-month-old juveniles at pHT 6.5-6.8 vs 7.4-7.8 without an ambient pH 8.0 reference.
- Excludes CGIG_OA_RNASEQ_PRJNA826964 (adult hepatopancreas, metabolic_resilience, resequenced RNA pools).

### Top 10 pooled associations (replicated signals first)

| feature_id_standardized | description | n_studies | n_independent_groups | pooled_effect | pooled_ci_low | pooled_ci_high | replication_adjusted_p_value | i2_percent | replicated |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NCBI:GeneID:105317043 | uncharacterized LOC105317043 | 2 | 2 | 0.0825475179414174 | -1.2287520518007717 | 1.3938470876836067 | 0.9999774212079999 | 0.0 | False |
| NCBI:GeneID:105317052 | uncharacterized LOC105317052 | 2 | 2 | -0.08281392890886433 | -1.7111793395773223 | 1.5455514817595937 | 0.9999774212079999 | 0.0 | False |
| NCBI:GeneID:105317056 | uncharacterized LOC105317056 | 2 | 2 | -0.013923864639824575 | -0.4992785480613681 | 0.47143081878171894 | 0.9999774212079999 | 0.0 | False |
| NCBI:GeneID:105317059 | uncharacterized LOC105317059 | 2 | 2 | 0.18712651482825954 | -1.7521234264637133 | 2.1263764561202323 | 0.9999774212079999 | 0.0 | False |
| NCBI:GeneID:105317071 | uncharacterized LOC105317071 | 2 | 2 | -0.6782223171816918 | -4.221215951848456 | 2.864771317485072 | 0.9999774212079999 | 0.0 | False |
| NCBI:GeneID:105317076 | DNA-dependent protein kinase catalytic subunit | 2 | 2 | -0.024539189204254592 | -0.8965694196077465 | 0.8474910411992373 | 0.9999774212079999 | 0.0 | False |
| NCBI:GeneID:105317077 | mitogen-activated protein kinase kinase kinase kinase 4 | 2 | 2 | -0.2437092594568094 | -1.403208022434739 | 0.9157895035211202 | 0.9999774212079999 | 0.0 | False |
| NCBI:GeneID:105317092 | uncharacterized LOC105317092 | 2 | 2 | 0.4309081391622731 | -1.923502470089016 | 2.7853187484135624 | 0.9999774212079999 | 0.0 | False |
| NCBI:GeneID:105317098 | polyglutamine-binding protein 1 | 2 | 2 | 0.09580455553497849 | -1.037670659701778 | 1.229279770771735 | 0.9999774212079999 | 0.0 | False |
| NCBI:GeneID:105317101 | UPF0489 protein C5orf22 homolog | 2 | 2 | 0.08279487989349578 | -2.342514584579137 | 2.5081043443661284 | 0.9999774212079999 | 0.0 | False |

## Cross-Context Comparison: Acute Heat Gill Meta-Analysis vs PRJNA694496 Constitutive Selection (Not Pooled)

Consistent with AREC's biological boundaries, constitutive larval expression in thermotolerance-selected oysters (`CGIG_THERMOTOL_RNASEQ_PRJNA694496`) is **not** pooled with acute adult/juvenile gill heat-shock responses (`acute_heat_response_gill`). Across 17,283 common genes: Pearson $r = 0.1036$, Spearman $\rho = 0.1314$; 1 genes are replicated in the acute stratum and reach FDR < 0.05 in the selection study (1 same direction, 0 opposite direction).

## Cross-Study Comparison: Sea Star Wasting Records (Not Pooled)

The seven sea star wasting records are compared gene by gene in `reports/analysis/sswd_cross_study/` (`scripts/compare_sswd_records.py`), pairing Pisaster ochraceus and Pycnopodia helianthoides genes by DIAMOND reciprocal best hits rather than through M. gigas. Effect sizes are not pooled.

- The two Pycnopodia coelomocyte challenges agree: Spearman 0.71 over 3,617 paired genes, and 499 of 519 genes significant in both (96.1%) move the same way.
- Coelomic fluid from the Vibrio pectenicida exposure (PRJNA1195080) agrees with the homogenate challenge: 3,356 of 3,476 genes significant in both (96.5%) move the same way (Spearman 0.63).
- POCH_dermis against PHEL_homogenate: 535 of 643 genes significant in both (83.2%) share direction (Spearman 0.29).
- POCH_dermis against PHEL_filtrate: 142 of 153 genes significant in both (92.8%) share direction (Spearman 0.40).
- POCH_dermis against PHEL_coelomic: 505 of 551 genes significant in both (91.7%) share direction (Spearman 0.39).
- POCH_pyloric against PHEL_homogenate: 769 of 980 genes significant in both (78.5%) share direction (Spearman 0.24).
- POCH_pyloric against PHEL_filtrate: 131 of 148 genes significant in both (88.5%) share direction (Spearman 0.30).
- POCH_pyloric against PHEL_coelomic: 640 of 753 genes significant in both (85.0%) share direction (Spearman 0.30).
- The Pisaster tube feet and laboratory epidermis records share too few significant genes with any Pycnopodia record to judge direction (11 genes at most).
- 151 genes rise and 47 fall in both Pycnopodia coelomocyte challenges and at least one Pisaster record, with no record against them. Annotated examples up: A disintegrin and metalloproteinase with thrombospondin motifs 1, mycocerosic acid synthase-like polyketide synthase, flavin-containing monooxygenase 5, inter-alpha-trypsin inhibitor heavy chain H4, synapse differentiation-inducing gene protein 1, transcription factor atf-2; down: serine racemase, metalloproteinase inhibitor 3-like, phosphoserine aminotransferase, xylose isomerase, headcase protein, WW domain-containing oxidoreductase.
- 185 of the 197 core genes tested in the PRJNA1195080 coelomic fluid reach FDR < 0.05 there, 185 in the core direction.

## Unpooled Harmonized Contrasts

56 harmonized contrasts are intentionally withheld from cross-study pooling:

- `CGIG_THERMOTOL_RNASEQ_PRJNA694496`: Constitutive ambient-temperature comparison between F2 thermotolerance-selected and control larvae; evaluated as a cross-context comparator against acute_heat_response_gill rather than pooled with acute heat shock.
- `CGIG_PESTO_F0_RNASEQ_PRJEB58194`: Same single BioProject (PRJEB58194) and laboratory pesticide mixture as CGIG_PESTO_F1DIRECT_RNASEQ_PRJEB58194; represents within-project intergenerational contrast rather than independent cross-study replication.
- `CGIG_PESTO_F1DIRECT_RNASEQ_PRJEB58194`: Same single BioProject (PRJEB58194) and laboratory pesticide mixture as CGIG_PESTO_F0_RNASEQ_PRJEB58194; lacks an independent second BioProject.
- `CGIG_TIRELEACHATE_RNASEQ_PRJNA856813`: Single BioProject and single shared-control dependence group (PRJNA856813_gill_controls) with CGIG_TIREPARTICLE_RNASEQ_PRJNA856813; cannot establish cross-study replication.
- `CGIG_TIREPARTICLE_RNASEQ_PRJNA856813`: Single BioProject and single shared-control dependence group (PRJNA856813_gill_controls) with CGIG_TIRELEACHATE_RNASEQ_PRJNA856813; cannot establish cross-study replication.
- `CGIG_STARVATION_RNASEQ_PRJEB86618`: Only harmonized oyster nutritional-limitation contrast; the other nutritional-limitation record, APLA_STARVATION_RNASEQ_PRJNA868810 (crown-of-thorns starfish stomach), is phylum-distant and not pooled with it.
- `CGIG_SALINITY_RNASEQ_PRJNA756710`: Only one harmonized salinity contrast.
- `CGIG_HAB_RNASEQ_PRJEB18614`: Only one harmonized harmful-algal-bloom contrast.
- `CGIG_OA_RNASEQ_PRJNA826964`: Adult hepatopancreas contrast (metabolic_resilience) with technical resequencing caveats; not biologically comparable to whole-organism OA strata.
- `CGIG_MULTISTRESS_RNASEQ_PRJNA913164`: Only one harmonized combined seawater-plus-emersion heatwave contrast.
- `APUR_VIBRIO_RESIST_RNASEQ_PRJNA891447`: Only harmonized disease-resistance family contrast in Argopecten purpuratus (constitutive expression in uninfected larvae, 2 v 2 families); cross-mapped to A. irradians and translated to M. gigas through the OrthoFinder v9 ortholog map, so it is not pooled with oyster strata.
- `APUR_VSPLENDIDUS_RNASEQ_PRJNA494400`: Scallop hemocyte V. splendidus response (2 v 2) translated to M. gigas through the OrthoFinder v9 ortholog map; cross-species pooling with the oyster Vibrio stratum has not been reviewed for comparability.
- `APLA_COLDSTARV_DIGESTIVE_RNASEQ_PRJNA1416491`: Crown-of-thorns starfish digestive gland, low against normal temperature under starvation (3 v 4); first echinoderm record, translated to M. gigas through phylum-distant OrthoFinder v9 orthology, and shares its 8 animals with the stomach and tube feet records (dependence group PRJNA1416491_animals). Cold exposure is not comparable with the oyster acute heat stratum.
- `APLA_COLDSTARV_STOMACH_RNASEQ_PRJNA1416491`: Crown-of-thorns starfish stomach, low against normal temperature under starvation (3 v 3); same 8 animals as the digestive gland and tube feet records (dependence group PRJNA1416491_animals), so not an independent replicate of them.
- `APLA_COLDSTARV_TUBEFEET_RNASEQ_PRJNA1416491`: Crown-of-thorns starfish tube feet, low against normal temperature under starvation (4 v 4); same 8 animals as the digestive gland and stomach records (dependence group PRJNA1416491_animals), so not an independent replicate of them.
- `APLA_CAPTIVITY_RNASEQ_PRJNA821257`: Crown-of-thorns starfish coelomocytes, captive day 30 against wild reef animals (8 v 11); captivity is confounded with site, season and library batch, the wild reference carries a strong field heat-shock signature, and effects reach M. gigas only through phylum-distant OrthoFinder v9 orthology. No other harmonized handling or transport contrast exists to pool with.
- `APLA_STARVATION_RNASEQ_PRJNA868810`: Crown-of-thorns starfish stomach, starved against fed (6 v 2); phylum-distant OrthoFinder v9 orthology, only 2 fed animals and an undeposited starvation regime, so it is not pooled with the oyster nutritional-limitation contrast (CGIG_STARVATION_RNASEQ_PRJEB86618).
- `POCH_HEAT_RNASEQ_PRJNA357374`: Ochre sea star tube feet, 8 days at +3 C (15 C) against the same animals at 12 C (9 pairs); moderate sustained warming confounded with time in captivity in a single sea-table system, not an acute heat shock, and effects reach M. gigas only through phylum-distant OrthoFinder v9 orthology. Not pooled with the oyster acute_heat_response_gill stratum.
- `POCH_SSWD_DERMIS_RNASEQ_PRJNA603587`: Ochre sea star dermis, wasting-symptomatic against asymptomatic wild animals (2 v 14); observational field disease status, each symptomatic animal alone in its site and sequencing batch, phylum-distant OrthoFinder v9 orthology, and the same animals as the pyloric caecum and tube feet records (dependence group PRJNA603587_animals). Not pooled with bivalve pathogen-challenge strata.
- `POCH_SSWD_PYLORIC_RNASEQ_PRJNA603587`: Ochre sea star pyloric caecum, wasting-symptomatic against asymptomatic wild animals (2 v 15); same animals as the dermis and tube feet records (dependence group PRJNA603587_animals), so not an independent replicate of them.
- `POCH_SSWD_TUBEFEET_RNASEQ_PRJNA603587`: Ochre sea star tube feet, wasting-symptomatic against asymptomatic wild animals (3 v 14 libraries, 16 animals); same animals as the dermis and pyloric caecum records (dependence group PRJNA603587_animals), so not an independent replicate of them.
- `POCH_SSWD_RNASEQ_PRJNA934423`: Ochre sea star epidermis, wasting against asymptomatic biopsies within stars over 15 days in the laboratory (~ individual + condition, 90 biopsies, 7 stars sampled in both states); natural disease progression without inoculation, state confounded with time unfed in artificial seawater, a weak signal (4 genes at FDR < 0.05) and phylum-distant OrthoFinder v9 orthology. Not pooled with bivalve pathogen-challenge strata or with the PRJNA603587 field records.
- `PHEL_SSWD_RNASEQ_PRJNA1440140`: Sunflower sea star coelomocytes, injected with raw against heat-killed wasting-star homogenate and sampled at the exposed star's first arm drop (~ cohort + condition, 12 v 13 stars over two trials); a lethal inoculation response, not variation in resistance, with more than half of tested genes at FDR < 0.05 and phylum-distant OrthoFinder v9 orthology. Not pooled with bivalve pathogen-challenge strata or with the ochre sea star wasting records.
- `PHEL_SSWD_RNASEQ_PRJNA270176`: Sunflower sea star coelomocytes, injected with the 0.22 um (virus-sized) fraction of wasting-star homogenate against the boiled fraction and sampled 9 days later at first lesions (~ condition, 2 v 3 stars after one QC outlier; 3 v 3 in the all-libraries fit); the filter would remove Vibrio pectenicida, so the agent is unresolved, collection site is partly confounded with treatment, and orthology to M. gigas is phylum-distant (OrthoFinder v9). Not pooled with bivalve pathogen-challenge strata or with the other sea star wasting records, although its response closely matches PHEL_SSWD_RNASEQ_PRJNA1440140.
- `PHEL_SSWD_RNASEQ_PRJNA1195080`: Sunflower sea star coelomic fluid from the exposure experiment that identified Vibrio pectenicida (Prentice et al. 2025, E2): exposed stars at first sign against controls at day 5 (~ condition, 5 v 6 different stars); rRNA-depleted metatranscriptomes with 3.6-8.2 million host fragments per library, sampling day differs between groups (within-star fits show the controls barely change while exposed stars reproduce the contrast), and orthology to M. gigas is phylum-distant (OrthoFinder v9). Not pooled with bivalve pathogen-challenge strata or with the other sea star wasting records, although its response closely matches PHEL_SSWD_RNASEQ_PRJNA1440140 and PHEL_SSWD_RNASEQ_PRJNA270176.
- `CROG_DELOUSING_RNASEQ_PRJNA559846`: Sea louse (Caligus rogercresseyi, a copepod parasite of farmed salmon) adult females 24 h after a sublethal delousing bath against unexposed lice of the same strain (~ strain + condition, 5 strains); each strain received a different drug (azamethiphos, deltamethrin or cypermethrin), each library pools five females, and only 3 of the 20 significant genes reach M. gigas through phylum-distant OrthoFinder v9 orthology (Arthropoda to Mollusca). The only copepod record; not pooled with any bivalve or sea star stratum, or with the brine shrimp pollutant records.
- `MGAL_VIBRIO_PRIMING_RNASEQ_PRJNA466718`: Mediterranean mussel hemocytes, priming contrast: the Vibrio splendidus response 24 h after a second injection minus the response 24 h after the first, each against seawater-injected controls, with mussels nested in arm and t0 baselines (3 v 3 mussels, 24 libraries). An arm-by-exposure interaction, not a single challenge against control, so its effects are on a different scale from the bivalve pathogen-challenge strata; the second dose was 10 times the first. Not pooled.
- `MEDU_NOISE_VIBRIO_RNASEQ_PRJEB91724`: Blue mussel (M. edulis x M. galloprovincialis hybrid) gill, cross-stress priming contrast: the Vibrio splendidus response of mussels kept 7 d with ship-noise playback minus that of silent-tank mussels (~ noise + vibrio + noise:vibrio, 6 different mussels per cell, 24 libraries). An interaction, not a single challenge against control, so its effects are on a different scale from the bivalve pathogen-challenge strata; each cell is one tank, the Vibrio strain is not known to be pathogenic to Mytilus, and noise is the only record of its stressor class. Not pooled.
- `MEDU_HEAT_RNASEQ_PRJNA1050756`: Blue mussel (M. edulis) gill on the day of reaching 25 C after a 2 C per day ramp, against mussels held at 20 C (~ source + condition, 12 v 12 mussels from two sources, 6 tanks per temperature), translated to M. gigas through the OrthoFinder v9 ortholog map. Milder and slower than the 30-35 C shocks of the oyster acute_heat_response_gill stratum, and cross-species pooling with it has not been reviewed for comparability. Not pooled.
- `MEDU_HEAT_34D_RNASEQ_PRJNA1050756`: Blue mussel (M. edulis) gill after 34 days at 25 C against mussels held at 20 C (~ source + condition, 12 v 10 mussels from two sources, 6 tanks per temperature), translated to M. gigas through the OrthoFinder v9 ortholog map. A chronic exposure timed to the LT50 of one source, so the 25 C mussels are survivors, and mapping rate is strongly confounded with temperature (r = 0.81). Same experiment and dependence group as MEDU_HEAT_RNASEQ_PRJNA1050756. Not pooled.
- `MEDU_HEAT_30C_RNASEQ_PRJNA1050756`: Blue mussel (M. edulis) gill on the day of reaching 30 C, close to the lethal temperature, against mussels held at 20 C (~ source + condition, 11 v 12 mussels from two sources), translated to M. gigas through the OrthoFinder v9 ortholog map. Its 20 C controls are those of MEDU_HEAT_RNASEQ_PRJNA1050756, and cross-species pooling with the oyster acute_heat_response_gill stratum has not been reviewed for comparability. Not pooled.
- `MEDU_HEAT_RNASEQ_PRJNA1369971`: Norwegian blue mussel (mostly M. edulis, with hybrids) gill held at 25 C against the 15 C acclimation temperature, pooled over two sources and two sampling days (about 3 and 34 days at 25 C; ~ block + condition, 20 v 20 mussels), translated to M. gigas through the OrthoFinder v9 ortholog map. One header tank per temperature, so temperature is not replicated at that level, and holding tanks per library are unknown; the response mixes acute and chronic exposure and is milder than the 30-35 C shocks of the oyster acute_heat_response_gill stratum. Same laboratory as MEDU_HEAT_RNASEQ_PRJNA1050756 but a separate experiment. Not pooled.
- `AFRA_NEEM_JUVENILE_RNASEQ_PRJNA1402122`: Brine shrimp (Artemia franciscana) nauplii after 24 h at 200 ppm nominal neem kernel extract against DMSO controls (3 v 3 wells of about 50 nauplii); each library pools live, abnormal and dead larvae, and 200 ppm is below the 24 h LC50 (292 ppm). Phylum-distant OrthoFinder v9 orthology (Arthropoda to Mollusca) translates about a third of the tested genes; the three brine shrimp records share one laboratory, extract batch and dependence group (PRJNA1402122_artemia_lab), and neem is the only botanical pesticide in the evidence. Not pooled.
- `AFRA_NEEM_MALE_RNASEQ_PRJNA1402122`: Brine shrimp (Artemia franciscana) adult males after 7 days at 250 ppm nominal neem kernel extract against DMSO controls (3 v 3 pools of three survivors). Phylum-distant OrthoFinder v9 orthology (Arthropoda to Mollusca) translates about a third of the tested genes; the three brine shrimp records share one laboratory, extract batch and dependence group (PRJNA1402122_artemia_lab), and neem is the only botanical pesticide in the evidence. Not pooled.
- `AFRA_NEEM_FEMALE_RNASEQ_PRJNA1402122`: Brine shrimp (Artemia franciscana) gravid adult females after 7 days at 250 ppm nominal neem kernel extract against DMSO controls (3 v 3 pools of three survivors, sequenced with their brood). Phylum-distant OrthoFinder v9 orthology (Arthropoda to Mollusca) translates about a third of the tested genes; the three brine shrimp records share one laboratory, extract batch and dependence group (PRJNA1402122_artemia_lab), and neem is the only botanical pesticide in the evidence. Not pooled.
- `MGAL_VIBRIO_BATH_RNASEQ_PRJNA1227433`: Mediterranean mussel hemocytes 24 h after a waterborne Vibrio splendidus bath against handled controls (~ condition, 3 v 2 mussels after one infected mussel failed QC), translated to M. gigas through the OrthoFinder v9 ortholog map; cross-species pooling with the oyster Vibrio stratum has not been reviewed for comparability, and strain and dose are not in the open metadata. Not pooled with MGAL_VIBRIO_PRIMING_RNASEQ_PRJNA466718, a different experiment (intramuscular injection) whose contrast is a priming interaction.
- `OLUR_LOWSALINITY_RNASEQ_PRJNA384801`: Whole adult Olympia oysters (Ostrea lurida, F2 of three populations) after a five-day ramp to 5 ppt and four days there, against 34 ppt (~ lane + population + condition, 18 v 17 oysters). Contigs of the authors' de novo transcriptome are assigned to O. edulis genes by DIAMOND and translated to M. gigas through the OrthoFinder v9 ortholog map. CGIG_SALINITY_RNASEQ_PRJNA756710 compares Vibrio-injected M. gigas gill at 10 and 30 ppt, and SGLO_LOWSALINITY_RNASEQ_PRJNA289038 a tissue pool of S. glomerata after a week at 10 ppt, so the three are not comparable. Not pooled.
- `SGLO_LOWSALINITY_RNASEQ_PRJNA289038`: Wild adult Sydney rock oysters (Saccostrea glomerata; one pool of gill, mantle, adductor and digestive gland per oyster) after one week at 22 C and 10 ppt, against 22 C and 33 ppt (~ condition, 6 v 6), quantified on S. cuccullata transcripts and translated to M. gigas through the OrthoFinder v9 ortholog map. Tissue, salinity and duration differ from the O. lurida and M. gigas salinity contrasts. Shares its six controls with the other two PRJNA289038 records (dependence group PRJNA289038_controls). Not pooled.
- `SGLO_HEAT_RNASEQ_PRJNA289038`: Wild adult Sydney rock oysters (Saccostrea glomerata; one pool of gill, mantle, adductor and digestive gland per oyster) after one week at 30 C and 33 ppt, against 22 C and 33 ppt (~ condition, 6 v 6), quantified on S. cuccullata transcripts and translated to M. gigas through the OrthoFinder v9 ortholog map. A week of constant sublethal warmth in pooled tissues is not comparable with the acute M. gigas gill heat stratum. Shares its six controls with the other two PRJNA289038 records (dependence group PRJNA289038_controls). Not pooled.
- `SGLO_MULTISTRESS_RNASEQ_PRJNA289038`: Wild adult Sydney rock oysters (Saccostrea glomerata; one pool of gill, mantle, adductor and digestive gland per oyster) after one week at 30 C and 15 ppt, against 22 C and 33 ppt (~ condition, 6 v 6), quantified on S. cuccullata transcripts and translated to M. gigas through the OrthoFinder v9 ortholog map. The only other combined-stressor contrast (CGIG_MULTISTRESS_RNASEQ_PRJNA913164) combines heat with air exposure. Shares its six controls with the other two PRJNA289038 records (dependence group PRJNA289038_controls). Not pooled.
- `SGLO_PAH_RNASEQ_PRJNA281433`: Wild adult Sydney rock oysters (Saccostrea glomerata; one pool of gill, mantle, adductor, gonad and digestive tissue per oyster) fed pyrene and fluoranthene for one week, against solvent-treated flour (~ condition, 6 v 5), quantified on S. cuccullata transcripts and translated to M. gigas through the OrthoFinder v9 ortholog map. The only hydrocarbon contrast in the registry, and its result is not distinguishable from shuffled labels. Not pooled.
- `SGLO_MULTISTRESS_HEART_RNASEQ_PRJNA804582`: Adult female Sydney rock oysters (Saccostrea glomerata; heart, pools of two) after 3 h at 30 C and 15 ppt, against 22 C and 34 ppt, all injected with TCAP peptide or seawater (~ injection + condition, 6 v 6), quantified on S. cuccullata transcripts and translated to M. gigas through the OrthoFinder v9 ortholog map. SGLO_MULTISTRESS_RNASEQ_PRJNA289038 applies the same heat and salinity for a week in pooled tissues, and the heart response does not repeat it. Comes from the same oysters as SGLO_MULTISTRESS_HEMOCYTE_RNASEQ_PRJNA804582 (dependence group PRJNA804582_oysters). Not pooled.
- `SGLO_MULTISTRESS_HEMOCYTE_RNASEQ_PRJNA804582`: Adult female Sydney rock oysters (Saccostrea glomerata; hemocytes, pools of two) after 3 h at 30 C and 15 ppt, against 22 C and 34 ppt, all injected with TCAP peptide or seawater (~ injection + condition, 6 v 6), quantified on S. cuccullata transcripts and translated to M. gigas through the OrthoFinder v9 ortholog map. SGLO_MULTISTRESS_RNASEQ_PRJNA289038 applies the same heat and salinity for a week in pooled tissues, so duration and tissue differ. The gene count depends on three of the six controls. Comes from the same oysters as SGLO_MULTISTRESS_HEART_RNASEQ_PRJNA804582 (dependence group PRJNA804582_oysters). Not pooled.
- `MGAL_GLYPHOSATE_D21_RNASEQ_PRJNA561723`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days at 100 ug/L glyphosate against controls (~ sex + condition, 6 v 6 mussels; sex unbalanced in the controls), translated to M. gigas through the OrthoFinder v9 ortholog map. Shares its controls with the other day-21 records of PRJNA561723 (dependence group PRJNA561723_padova_glyphosate), the tank layout is unreported, and no other herbicide record exists to pool with. 229 genes, above all 20 label shuffles. Not pooled.
- `MGAL_AMPA_D21_RNASEQ_PRJNA561723`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days at 100 ug/L AMPA against controls (~ sex + condition, 6 v 6 mussels; sex unbalanced in the controls), translated to M. gigas through the OrthoFinder v9 ortholog map. Shares its controls with the other day-21 records of PRJNA561723 (dependence group PRJNA561723_padova_glyphosate), the tank layout is unreported, and no other herbicide record exists to pool with. 43 genes, below the median of 20 label shuffles: a near-null contrast. Not pooled.
- `MGAL_GLYPHOSATE_AMPA_D21_RNASEQ_PRJNA561723`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days at 100 ug/L glyphosate plus 100 ug/L AMPA against controls (~ sex + condition, 6 v 6 mussels; sex unbalanced in the controls), translated to M. gigas through the OrthoFinder v9 ortholog map. Shares its controls with the other day-21 records of PRJNA561723 (dependence group PRJNA561723_padova_glyphosate), the tank layout is unreported, and no other herbicide record exists to pool with. 95 genes, within the range of 20 label shuffles. Not pooled.
- `MGAL_CBZ_RNASEQ_PRJNA611904`: Mediterranean mussel (M. galloprovincialis) digestive gland after 28 days of 1 ug/L carbamazepine against controls at pH 8.1 (5 v 5 pools of 5 mussels from duplicate tanks), translated to M. gigas through the OrthoFinder v9 ortholog map. Most reads are mitochondrial rRNA, so only 0.4-16 M reads map per library, and the three PRJNA611904 records share their controls (dependence group PRJNA611904_ancona_carbamazepine_ph). 57 genes, within the range of 20 label shuffles; carbamazepine is the only pharmaceutical record. Not pooled.
- `MGAL_LOW_PH_RNASEQ_PRJNA611904`: Mediterranean mussel (M. galloprovincialis) digestive gland after 28 days of pH 7.6 against controls at pH 8.1 (5 v 5 pools of 5 mussels from duplicate tanks), translated to M. gigas through the OrthoFinder v9 ortholog map. Most reads are mitochondrial rRNA, so only 0.4-16 M reads map per library, and the three PRJNA611904 records share their controls (dependence group PRJNA611904_ancona_carbamazepine_ph). 226 genes, above all 20 label shuffles. Mussel digestive gland after four weeks is not comparable with the oyster larval and gill acidification records, and cross-species pooling has not been reviewed. Not pooled.
- `MGAL_CBZ_LOW_PH_RNASEQ_PRJNA611904`: Mediterranean mussel (M. galloprovincialis) digestive gland after 28 days of 1 ug/L carbamazepine at pH 7.6 against controls at pH 8.1 (5 v 5 pools of 5 mussels from duplicate tanks), translated to M. gigas through the OrthoFinder v9 ortholog map. Most reads are mitochondrial rRNA, so only 0.4-16 M reads map per library, and the three PRJNA611904 records share their controls (dependence group PRJNA611904_ancona_carbamazepine_ph). A two-stressor contrast whose 155 genes lie within the range of 20 label shuffles and mostly lose significance with mapping rate as a covariate. Not pooled.
- `MGAL_MP_CE_RNASEQ_PRJNA1013380`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days of 0.1 mg/L virgin cellulose microparticles against controls (5 v 5 tank pools of 3 mussels), translated to M. gigas through the OrthoFinder v9 ortholog map. The seven particle records of PRJNA1013380 share their controls (dependence group PRJNA1013380_siena_microparticles) and no other microplastic record exists to pool with. 39 genes, within the range of 20 label shuffles. Not pooled.
- `MGAL_MP_MBV_RNASEQ_PRJNA1013380`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days of 0.1 mg/L virgin Mater-Bi microparticles against controls (5 v 5 tank pools of 3 mussels), translated to M. gigas through the OrthoFinder v9 ortholog map. The seven particle records of PRJNA1013380 share their controls (dependence group PRJNA1013380_siena_microparticles) and no other microplastic record exists to pool with. 18 genes, below the median of 20 label shuffles: a near-null contrast. Not pooled.
- `MGAL_MP_MBI_RNASEQ_PRJNA1013380`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days of 0.1 mg/L sea-incubated Mater-Bi microparticles against controls (5 v 5 tank pools of 3 mussels), translated to M. gigas through the OrthoFinder v9 ortholog map. The seven particle records of PRJNA1013380 share their controls (dependence group PRJNA1013380_siena_microparticles) and no other microplastic record exists to pool with. 78 genes, within the range of 20 label shuffles. Not pooled.
- `MGAL_MP_PCLV_RNASEQ_PRJNA1013380`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days of 0.1 mg/L virgin polycaprolactone microparticles against controls (5 v 5 tank pools of 3 mussels), translated to M. gigas through the OrthoFinder v9 ortholog map. The seven particle records of PRJNA1013380 share their controls (dependence group PRJNA1013380_siena_microparticles) and no other microplastic record exists to pool with. 207 genes, within the range of 20 label shuffles. Not pooled.
- `MGAL_MP_PCLI_RNASEQ_PRJNA1013380`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days of 0.1 mg/L sea-incubated polycaprolactone microparticles against controls (5 v 5 tank pools of 3 mussels), translated to M. gigas through the OrthoFinder v9 ortholog map. The seven particle records of PRJNA1013380 share their controls (dependence group PRJNA1013380_siena_microparticles) and no other microplastic record exists to pool with. 941 genes, far above all 20 label shuffles. Not pooled.
- `MGAL_MP_PEV_RNASEQ_PRJNA1013380`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days of 0.1 mg/L virgin polyethylene microparticles against controls (5 v 5 tank pools of 3 mussels), translated to M. gigas through the OrthoFinder v9 ortholog map. The seven particle records of PRJNA1013380 share their controls (dependence group PRJNA1013380_siena_microparticles) and no other microplastic record exists to pool with. 59 genes, within the range of 20 label shuffles. Not pooled.
- `MGAL_MP_PEI_RNASEQ_PRJNA1013380`: Mediterranean mussel (M. galloprovincialis) digestive gland after 21 days of 0.1 mg/L sea-incubated polyethylene microparticles against controls (5 v 5 tank pools of 3 mussels), translated to M. gigas through the OrthoFinder v9 ortholog map. The seven particle records of PRJNA1013380 share their controls (dependence group PRJNA1013380_siena_microparticles) and no other microplastic record exists to pool with. 112 genes, within the range of 20 label shuffles. Not pooled.
