NODE_TYPES = ["gene", "transcription_factor", "protein", "pathway", "biological_process",
              "rice_genotype", "experimental_condition", "tissue", "salt_stress_phenotype"]
EDGE_TYPES = {
    "encodes_protein": {"directed": True},
    "protein_interacts_with": {"directed": False},
    "tf_regulates": {"directed": True},
    "coexpressed_with": {"directed": False},
    "gene_in_pathway": {"directed": True},
    "gene_associated_with_salt_response": {"directed": True},
    "genotype_exhibits_phenotype": {"directed": True},
}
REQUIRED_EDGE_FIELDS = ["source", "destination", "relationship_type", "directed", "evidence_source",
                        "evidence_id", "confidence", "evidence_category", "provenance", "edge_id"]
