"""Unit tests for deterministic clinical table-row resolution and review screening."""

from __future__ import annotations

import pytest

from pipeline.clinical_row_carrier import (
    ClinicalRowIndex,
    inspect_clinical_table_row,
    is_nonclinical_study,
    is_review_meta_paper,
)


class TestReviewMetaPaper:
    def test_identifies_pure_reviews_and_meta_analyses(self) -> None:
        assert is_review_meta_paper({"study_design": "review_meta"}) is not None
        assert (
            is_review_meta_paper(
                {
                    "study_type": (
                        "Systematic review and descriptive synthesis of observational "
                        "human SUDEP studies; no primary genotyping"
                    )
                }
            )
            is not None
        )
        assert (
            is_review_meta_paper(
                {
                    "study_type": (
                        "Systematic review and random-effects meta-analysis of "
                        "human genetic association studies"
                    )
                }
            )
            is not None
        )
        assert (
            is_review_meta_paper(
                {"study_type": "Literature review"},
                title="Inherited channelopathies: a literature review",
            )
            is not None
        )

    def test_preserves_primary_clinical_studies_and_burden_meta_analyses(self) -> None:
        assert (
            is_review_meta_paper(
                {
                    "study_type": (
                        "Human case-control rare-variant burden meta-analysis "
                        "of six left ventricular noncompaction cohorts"
                    )
                }
            )
            is None
        )
        assert (
            is_review_meta_paper(
                {"study_type": "Case report and literature review"},
                title="Long QT syndrome with KCNH2 mutation: case report and review of the literature",
            )
            is None
        )
        assert (
            is_review_meta_paper(
                {
                    "study_type": (
                        "Retrospective chart review of a multi-variant case series "
                        "from a CPVT registry"
                    )
                }
            )
            is None
        )
        assert (
            is_review_meta_paper(
                {
                    "study_type": (
                        "Narrative review of observational LQT1 founder-cohort "
                        "studies, with an updated South African carrier count"
                    )
                }
            )
            is None
        )
        assert (
            is_review_meta_paper(
                {"study_design": "case_series", "study_type": "Systematic review"}
            )
            is None
        )


class TestNonclinicalStudyGuard:
    @pytest.mark.parametrize(
        "design",
        [
            "functional_invitro",
            "review_meta",
            "gwas",
            "cohort_population",
            "cohort_biobank",
        ],
    )
    def test_blocks_nonclinical_closed_enums(self, design: str) -> None:
        assert is_nonclinical_study({"study_design": design}) is not None

    def test_blocks_invitro_animal_gwas_free_text(self) -> None:
        assert (
            is_nonclinical_study(
                {"study_type": "In vitro functional electrophysiology study"}
            )
            is not None
        )
        assert (
            is_nonclinical_study(
                {
                    "study_type": "Preclinical knock-in mouse study with functional assays"
                }
            )
            is not None
        )
        assert (
            is_nonclinical_study(
                {"study_type": "Multicenter case-control genome-wide association study"}
            )
            is not None
        )

    def test_allows_primary_clinical_cohorts_even_with_secondary_assays(self) -> None:
        assert (
            is_nonclinical_study(
                {
                    "study_type": (
                        "Clinical genetic screening of a congenital long QT syndrome "
                        "case series with in vitro functional characterization"
                    )
                }
            )
            is None
        )
        assert (
            is_nonclinical_study(
                {
                    "study_type": (
                        "Retrospective observational clinical whole-exome sequencing "
                        "referral cohort"
                    )
                }
            )
            is None
        )


class TestStratumTableResolution:
    _STACKED_SOURCE = (
        "# Methods\n"
        "Variants seen in controls more than once were considered polymorphisms "
        "for purposes of this study.\n\n"
        "# SUPPLEMENTAL FILE 1\n"
        "### Page 1\n"
        "Table 2. Compendium Summary of All Mutations\n"
        "Gene\n"
        "Exon\n"
        "Nucleotide Change\n"
        "Mutation\n"
        "Mutation Type\n"
        "Location\n"
        "Number Ethnicity\n"
        "Status\n"
        "KCNQ1\n"
        "1 153 C>G\n"
        "Y51X\n"
        "Nonsense\n"
        "N-Terminal\n"
        "4 W\n"
        "Case\n"
        "KCNQ1\n"
        "1 328 G>A\n"
        "V110I\n"
        "Missense\n"
        "N-Terminal\n"
        "1 W\n"
        "Rare control\n"
        "KCNQ1\n"
        "10 1343 C>G\n"
        "P448R\n"
        "Missense\n"
        "C-Terminal\n"
        "29 A>B\n"
        "Polymorphism\n"
    )

    def test_resolves_stacked_case_control_and_control_defined_polymorphism(
        self,
    ) -> None:
        idx = ClinicalRowIndex(self._STACKED_SOURCE)

        case_q = "KCNQ1\n1 153 C>G\nY51X\nNonsense\nN-Terminal\n4 W\nCase"
        case_res = idx.inspect(
            case_q, "Supplemental Table 2", allow_implicit_carrier=False
        )
        assert case_res is not None
        assert case_res.kind == "case_stratum"
        assert case_res.count_type == "case"

        ctrl_q = "KCNQ1\n1 328 G>A\nV110I\nMissense\nN-Terminal\n1 W\nRare control"
        ctrl_res = idx.inspect(
            ctrl_q, "Supplemental Table 2", allow_implicit_carrier=False
        )
        assert ctrl_res is not None
        assert ctrl_res.kind == "control_stratum"
        assert (ctrl_res.carriers, ctrl_res.affected, ctrl_res.unaffected) == (1, 0, 1)

        poly_q = "KCNQ1\n10 1343 C>G\nP448R\nMissense\nC-Terminal\n29 A>B\nPolymorphism"
        poly_res = idx.inspect(
            poly_q, "Supplemental Table 2", allow_implicit_carrier=False
        )
        assert poly_res is not None
        assert poly_res.kind == "control_stratum"
        assert (poly_res.carriers, poly_res.affected, poly_res.unaffected) == (
            29,
            0,
            29,
        )
        assert poly_res.rule == "source_table_row_control_poly_v1"

    def test_refuses_polymorphism_without_control_definition_in_text(self) -> None:
        no_def = self._STACKED_SOURCE.replace(
            "Variants seen in controls more than once were considered polymorphisms "
            "for purposes of this study.",
            "All coding variants were sequenced in cases and controls.",
        )
        poly_q = "KCNQ1\n10 1343 C>G\nP448R\nMissense\nC-Terminal\n29 A>B\nPolymorphism"
        assert (
            inspect_clinical_table_row(no_def, poly_q, "Supplemental Table 2") is None
        )

    def test_refuses_single_arm_table_lacking_case_control_balance(self) -> None:
        cases_only = (
            "Table 2. Compendium\n"
            "| Gene | Variant | Number | Status |\n"
            "| --- | --- | --- | --- |\n"
            "| KCNQ1 | p.Tyr51Ter | 4 | Case |\n"
            "| KCNQ1 | p.Pro73Thr | 2 | Case |\n"
        )
        assert (
            inspect_clinical_table_row(
                cases_only, "| KCNQ1 | p.Tyr51Ter | 4 | Case |", "Table 2"
            )
            is None
        )

    def test_resolves_pipe_table_case_and_control_strata(self) -> None:
        pipe = (
            "Table 2. Case-control variants\n"
            "| Gene | Variant | Number | Status |\n"
            "| --- | --- | --- | --- |\n"
            "| KCNQ1 | p.Tyr51Ter | 4 | Case |\n"
            "| KCNQ1 | p.Val110Ile | 3 | Healthy control |\n"
        )
        case_res = inspect_clinical_table_row(
            pipe, "| KCNQ1 | p.Tyr51Ter | 4 | Case |", "Table 2"
        )
        assert case_res is not None and case_res.kind == "case_stratum"

        ctrl_res = inspect_clinical_table_row(
            pipe, "| KCNQ1 | p.Val110Ile | 3 | Healthy control |", "Table 2"
        )
        assert ctrl_res is not None
        assert ctrl_res.kind == "control_stratum"
        assert (ctrl_res.carriers, ctrl_res.affected, ctrl_res.unaffected) == (3, 0, 3)


class TestImplicitSingleCarrierRow:
    _FIXED_WIDTH = (
        "Supplemental Table 1: Compendium of variants identified by WES testing\n\n"
        "Position          Desig   Gene    Location   Nucleotide         Amino Acid       Zygosity\n"
        "Chr1: 237205857   VUS     RYR2    Exon 1     c.36G>C            p.Q12H           Het\n"
        "Chr1: 237433824   VUS     RYR2    Exon 2     c.76G>A            p.A26T           Hom\n"
    )

    def test_infers_one_carrier_from_uncounted_zygosity_row(self) -> None:
        q = "Chr1: 237205857   VUS     RYR2    Exon 1     c.36G>C            p.Q12H           Het"
        res = inspect_clinical_table_row(
            self._FIXED_WIDTH, q, "S1/1", allow_implicit_carrier=True
        )
        assert res is not None
        assert res.kind == "implicit_carrier"
        assert (res.carriers, res.affected, res.unaffected) == (1, None, None)

        # Refused when allow_implicit_carrier is False (non-clinical study).
        assert (
            inspect_clinical_table_row(
                self._FIXED_WIDTH, q, "S1/1", allow_implicit_carrier=False
            )
            is None
        )

    def test_refuses_when_count_or_assay_or_gwas_column_present(self) -> None:
        with_count = (
            "Table 1. Clinical variants\n"
            "| Gene | Variant | Zygosity | No. of patients |\n"
            "| --- | --- | --- | --- |\n"
            "| RYR2 | p.Q12H | Het | 3 |\n"
        )
        assert (
            inspect_clinical_table_row(
                with_count,
                "| RYR2 | p.Q12H | Het | 3 |",
                "Table 1",
                allow_implicit_carrier=True,
            )
            is None
        )

        assay = (
            "Table 1. Patch-clamp properties\n"
            "| Variant | Zygosity | Current density (pA/pF) |\n"
            "| --- | --- | --- |\n"
            "| p.F1473A | Het | 9.6 |\n"
        )
        assert (
            inspect_clinical_table_row(
                assay,
                "| p.F1473A | Het | 9.6 |",
                "Table 1",
                allow_implicit_carrier=True,
            )
            is None
        )

        intergenic = (
            "Table S4. WGS annotations\n"
            "| Chr | Pos | Variant | Genotype | Annotation |\n"
            "| --- | --- | --- | --- | --- |\n"
            "| chr7 | 150600877 | c.100C>T | Het | intergenic dist=41167 |\n"
        )
        assert (
            inspect_clinical_table_row(
                intergenic,
                "| chr7 | 150600877 | c.100C>T | Het | intergenic dist=41167 |",
                "Table S4",
                allow_implicit_carrier=True,
            )
            is None
        )

    @pytest.mark.parametrize(
        "caption",
        [
            "Table 2. Previously reported RYR2 variants from the literature",
            "Table 2. Variants found in healthy controls",
            "Table 2. Functional properties of the variants",
            "Table 2. Variants listed in ClinVar",
        ],
    )
    def test_refuses_by_caption_what_the_columns_alone_would_accept(
        self, caption: str
    ) -> None:
        def table(text: str) -> str:
            return (
                f"{text}\n| Gene | Variant | Zygosity |\n| --- | --- | --- |\n"
                "| RYR2 | p.Q12H | Het |\n| RYR2 | p.R420W | Het |\n"
            )

        row = "| RYR2 | p.Q12H | Het |"
        # The same columns under a patient caption give one carrier, so only
        # the caption separates the two outcomes.
        accepted = inspect_clinical_table_row(
            table("Table 2. Variants found in the study probands"),
            row,
            "Table 2",
            allow_implicit_carrier=True,
        )
        assert accepted is not None and accepted.carriers == 1
        assert (
            inspect_clinical_table_row(
                table(caption), row, "Table 2", allow_implicit_carrier=True
            )
            is None
        )
