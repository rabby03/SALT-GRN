# TF Mapping Report (v2)

## Sources attempted

- PlantTFDB Osj TF list: retrieved (2,408 TFs, LOC_Os IDs). Direct ID matching to MSU loci: 0/250 seeds (identifier systems differ).

- STRING UniProt bridge: 665 TF accessions resolved; seed overlap = 1 TF-annotated seed (adopted in v1 graph).

- STRING 5-digit LOC forms for unresolved seeds: 0/30 resolved (tested, rejected).

- GO TF-activity terms (GO:0003700 etc.) in existing QuickGO annotations: +4 seeds (Os05g0395600, Os06g0101800, Os07g0158500, Os11g0658700), mostly IEA evidence — tested, **not adopted** (would change graph for marginal, low-evidence gain; recorded in `tf_go_test.json`).

- UniProt gene-name search for 37 STRING-unresolved seeds: 0 recovered.

- PlantRegMap regulatory network (attempt 1): failed — fetch failed after 1 retries: https://plantregmap.cbi.pku.edu.cn/download/RegulatoryNetwork/Osa.regulatory_network.txt.gz :: HTTPSConnection

- PlantRegMap download page (attempt 2): failed — fetch failed after 1 retries: https://plantregmap.cbi.pku.edu.cn/download.php?species=Osa :: HTTPSConnectionPool(host='plantregmap.cbi.pku.e

- EuropePMC rice DAP-seq literature probe: ok — hits=1413


## Conclusion
No direct rice TF-target edge set was retrieved in this cycle (PlantRegMap unreachable; DAP-seq evidence not available as a ready TF-target table via these probes). TF family membership (1 seed via UniProt bridge; +4 via GO TF-activity, tested not adopted) is retained as annotation only. Network remains an evidence-integrated association network; no regulatory directionality invented.
TF family membership $≠$ regulation. No direct TF-target edges were fabricated; the network is an evidence-integrated association network with exactly 1 TF-annotated seed node in the v1 graph. Any future adoption of GO-derived TF annotation (+4 seeds) should be via a new graph version with full revalidation, not silent patching.
