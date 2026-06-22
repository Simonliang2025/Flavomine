"""Built-in simplified pathway templates for FlavoMine plotting.

These templates are original schematic layouts. They use KEGG map IDs only as
organizational labels and do not embed KEGG pathway images.
"""

from __future__ import annotations

import pandas as pd


PATHWAY_NAMES = {
    "map00941": "Flavonoid biosynthesis",
    "map00942": "Anthocyanin biosynthesis",
    "map00943": "Isoflavonoid biosynthesis",
    "map00944": "Flavone and flavonol biosynthesis",
}


def _row(pathway_id, step_id, step_label, enzyme_family, pathway_branch, order, x, y, up, down, branch):
    return {
        "pathway_id": pathway_id,
        "pathway_name": PATHWAY_NAMES[pathway_id],
        "step_id": step_id,
        "step_label": step_label,
        "enzyme_family": enzyme_family,
        "pathway_branch": pathway_branch,
        "display_order": order,
        "x": x,
        "y": y,
        "upstream_metabolite": up,
        "downstream_metabolite": down,
        "branch_label": branch,
    }


TEMPLATE_ROWS = [
    _row("map00941", "PHENYL_PAL", "PAL", "PAL", "phenylpropanoid_branch", 1, 0, 3, "Phenylalanine", "Cinnamic acid", "Upstream"),
    _row("map00941", "PHENYL_C4H", "C4H", "C4H_CYP73A", "phenylpropanoid_branch", 2, 1, 3, "Cinnamic acid", "p-Coumaric acid", "Upstream"),
    _row("map00941", "PHENYL_4CL", "4CL", "4CL", "phenylpropanoid_branch", 3, 2, 3, "p-Coumaric acid", "p-Coumaroyl-CoA", "Upstream"),
    _row("map00941", "CORE_CHS", "CHS", "CHS", "core_branch", 4, 3, 3, "p-Coumaroyl-CoA", "Naringenin chalcone", "Core"),
    _row("map00941", "CORE_CHI", "CHI", "CHI", "core_branch", 5, 4, 3, "Naringenin chalcone", "Naringenin", "Core"),
    _row("map00941", "ANTH_F3H", "F3H", "F3H", "anthocyanin_branch", 6, 5, 4.4, "Naringenin", "Dihydroflavonols", "Anthocyanin"),
    _row("map00941", "ANTH_DFR", "DFR", "DFR", "anthocyanin_branch", 7, 6, 4.4, "Dihydroflavonols", "Leucoanthocyanidins", "Anthocyanin"),
    _row("map00941", "ANTH_ANS", "ANS", "ANS", "anthocyanin_branch", 8, 7, 4.4, "Leucoanthocyanidins", "Anthocyanidins", "Anthocyanin"),
    _row("map00941", "ANTH_UGT", "UGT / UFGT-like", "UGT", "anthocyanin_branch", 9, 8, 4.4, "Anthocyanidins", "Anthocyanin glycosides", "Anthocyanin"),
    _row("map00941", "PA_ANR", "ANR", "ANR", "proanthocyanidin_branch", 10, 8, 5.5, "Anthocyanidins", "Proanthocyanidins", "PA"),
    _row("map00941", "PA_LAR", "LAR", "LAR", "proanthocyanidin_branch", 11, 7, 5.5, "Leucoanthocyanidins", "Catechins", "PA"),
    _row("map00941", "FLAVONOL_FLS", "FLS", "FLS", "flavonol_branch", 12, 6, 2.2, "Dihydroflavonols", "Flavonols", "Flavonol"),
    _row("map00941", "FLAVONOL_MOD", "UGT/OMT/Acyl", "UGT", "flavonol_branch", 13, 7, 2.2, "Flavonols", "Modified flavonols", "Flavonol"),
    _row("map00941", "FLAVONE_FNS", "FNS", "FNS", "flavone_branch", 14, 5, 1.1, "Naringenin", "Flavones", "Flavone"),
    _row("map00941", "FLAVONE_FNS_CYP", "FNS CYP93B", "FNS_CYP93B", "flavone_branch", 15, 6, 1.1, "Naringenin", "Flavones", "Flavone"),
    _row("map00941", "FLAVONE_MOD", "UGT/OMT", "OMT", "flavone_branch", 16, 7, 1.1, "Flavones", "Modified flavones", "Flavone"),
    _row("map00941", "HYDROX_F3H75B", "F3'H", "F3H_CYP75B", "hydroxylation_branch", 17, 6, 3.3, "Flavanones", "Cyanidin-type precursors", "Hydroxylation"),
    _row("map00941", "HYDROX_F35H", "F3'5'H", "F3_5_H_CYP75A", "hydroxylation_branch", 18, 7, 3.3, "Flavanones", "Delphinidin-type precursors", "Hydroxylation"),
    _row("map00942", "ANTH_DFR", "DFR", "DFR", "anthocyanin_branch", 1, 0, 2.5, "Dihydroflavonols", "Leucoanthocyanidins", "Anthocyanin"),
    _row("map00942", "ANTH_ANS", "ANS", "ANS", "anthocyanin_branch", 2, 1.5, 2.5, "Leucoanthocyanidins", "Anthocyanidins", "Anthocyanin"),
    _row("map00942", "ANTH_UGT", "UGT / UFGT-like", "UGT", "anthocyanin_branch", 3, 3, 2.5, "Anthocyanidins", "Anthocyanin glycosides", "Anthocyanin"),
    _row("map00942", "ANTH_OMT", "OMT", "OMT", "anthocyanin_branch", 4, 4.5, 2.5, "Anthocyanin glycosides", "Methylated anthocyanins", "Anthocyanin"),
    _row("map00942", "ANTH_ACYL", "Acyltransferase", "ACYLTRANSFERASE", "anthocyanin_branch", 5, 6, 2.5, "Anthocyanin glycosides", "Acylated anthocyanins", "Anthocyanin"),
    _row("map00942", "CYAN_F3H75B", "F3'H", "F3H_CYP75B", "anthocyanin_branch", 6, 1.5, 3.7, "Pelargonidin-type", "Cyanidin-type", "Cyanidin"),
    _row("map00942", "DELPH_F35H", "F3'5'H", "F3_5_H_CYP75A", "anthocyanin_branch", 7, 1.5, 1.3, "Cyanidin-type", "Delphinidin-type", "Delphinidin"),
    _row("map00943", "ISO_CHS", "CHS", "CHS", "isoflavonoid_branch", 1, 0, 2.5, "p-Coumaroyl-CoA", "Naringenin chalcone", "Isoflavonoid"),
    _row("map00943", "ISO_CHI", "CHI", "CHI", "isoflavonoid_branch", 2, 1, 2.5, "Naringenin chalcone", "Naringenin", "Isoflavonoid"),
    _row("map00943", "ISO_CHR", "CHR", "CHR", "isoflavonoid_branch", 3, 2, 3.4, "Chalcones", "Liquiritigenin", "Isoflavonoid"),
    _row("map00943", "ISO_IFS", "IFS", "IFS", "isoflavonoid_branch", 4, 3, 2.5, "Naringenin / Liquiritigenin", "Isoflavone skeleton", "Isoflavonoid"),
    _row("map00943", "ISO_FNS_CYP", "FNS CYP93B", "FNS_CYP93B", "isoflavonoid_branch", 5, 3, 1.5, "Naringenin", "Isoflavone-like products", "Isoflavonoid"),
    _row("map00943", "ISO_CYP81E", "CYP81E", "CYP81E", "isoflavonoid_branch", 6, 4, 2.5, "Isoflavone skeleton", "Hydroxyisoflavones", "Isoflavonoid"),
    _row("map00943", "ISO_IFR", "IFR", "IFR", "isoflavonoid_branch", 7, 4, 3.4, "Isoflavones", "Isoflavanones", "Isoflavonoid"),
    _row("map00943", "ISO_OMT", "OMT", "OMT", "isoflavonoid_branch", 8, 5, 2.5, "Hydroxyisoflavones", "Methylated isoflavones", "Isoflavonoid"),
    _row("map00943", "ISO_UGT", "UGT", "UGT", "isoflavonoid_branch", 9, 6, 2.5, "Methylated isoflavones", "Isoflavone glycosides", "Isoflavonoid"),
    _row("map00943", "ISO_ACYL", "Acyltransferase", "ACYLTRANSFERASE", "isoflavonoid_branch", 10, 7, 2.5, "Isoflavone glycosides", "Modified isoflavonoids", "Isoflavonoid"),
    _row("map00944", "FLAVONE_FNS", "FNS", "FNS", "flavone_branch", 1, 0, 3.2, "Naringenin", "Flavones", "Flavone"),
    _row("map00944", "FLAVONE_FNS_CYP", "FNS CYP93B", "FNS_CYP93B", "flavone_branch", 2, 1.5, 3.2, "Naringenin", "Flavones", "Flavone"),
    _row("map00944", "FLAVONE_OMT", "OMT", "OMT", "flavone_branch", 3, 3, 3.2, "Flavones", "Methylated flavones", "Flavone"),
    _row("map00944", "FLAVONE_UGT", "UGT", "UGT", "flavone_branch", 4, 4.5, 3.2, "Flavones", "Flavone glycosides", "Flavone"),
    _row("map00944", "FLAVONOL_F3H", "F3H", "F3H", "flavonol_branch", 5, 0, 1.6, "Naringenin", "Dihydroflavonols", "Flavonol"),
    _row("map00944", "FLAVONOL_FLS", "FLS", "FLS", "flavonol_branch", 6, 1.5, 1.6, "Dihydroflavonols", "Flavonols", "Flavonol"),
    _row("map00944", "FLAVONOL_UGT", "UGT", "UGT", "flavonol_branch", 7, 3, 1.6, "Flavonols", "Flavonol glycosides", "Flavonol"),
    _row("map00944", "FLAVONOL_OMT", "OMT", "OMT", "flavonol_branch", 8, 4.5, 1.6, "Flavonols", "Methylated flavonols", "Flavonol"),
    _row("map00944", "FLAVONOL_ACYL", "Acyltransferase", "ACYLTRANSFERASE", "flavonol_branch", 9, 6, 1.6, "Flavonol glycosides", "Acylated flavonols", "Flavonol"),
    _row("map00944", "HYDROX_F3H75B", "F3'H", "F3H_CYP75B", "flavonol_branch", 10, 1.5, 0.5, "Dihydroflavonols", "Hydroxylated flavonols", "Hydroxylation"),
    _row("map00944", "HYDROX_F35H", "F3'5'H", "F3_5_H_CYP75A", "flavonol_branch", 11, 3, 0.5, "Dihydroflavonols", "Trihydroxylated flavonols", "Hydroxylation"),
]


def get_pathway_templates(pathways: list[str] | None = None) -> pd.DataFrame:
    """Return built-in pathway templates as a DataFrame."""
    df = pd.DataFrame(TEMPLATE_ROWS)
    if pathways:
        df = df[df["pathway_id"].isin(pathways)].copy()
    return df.sort_values(["pathway_id", "display_order"]).reset_index(drop=True)


def template_families(pathways: list[str] | None = None) -> set[str]:
    """Return enzyme families represented by selected templates."""
    return set(get_pathway_templates(pathways)["enzyme_family"].dropna().astype(str))
