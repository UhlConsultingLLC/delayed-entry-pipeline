"""The run report's notes that explain rows of the tables: the stability rule's "conditional on t*" rows and the
quasi-independence check (made-up values; no R needed)."""
from types import SimpleNamespace

import pandas as pd

from delayed_entry.adapters import genie_bpc
from delayed_entry.reports import NO_DEATH_BEFORE_T_STAR, Results
from delayed_entry.run import labels
from delayed_entry.settings import load_settings
from helpers import CRC_SETTINGS

DAYS_PER_MONTH = 365.25 / 12


def test_the_t_star_label_is_the_one_r_is_given():
    assert labels(load_settings(CRC_SETTINGS))["no_death_before_t_star"] == NO_DEATH_BEFORE_T_STAR


def stability_note(st: pd.DataFrame, bias: pd.DataFrame) -> str:
    results = SimpleNamespace(has=lambda name: True, r=lambda name: st, s=SimpleNamespace(read=lambda key: 20),
                              dpm=DAYS_PER_MONTH)
    return Results.stability_explained(results, bias)


def test_the_stability_note_gives_each_t_star_to_the_month_and_which_conditional_rows_are_labeled():
    st = pd.DataFrame({"group": ["A", "B", "C", "D"], "t_star_days": [91.3, 15.0, 400.0, None],
                       "co_primary": [True, False, True, False], "deaths_by_t_star": [7, 0, 9, 8]})
    bias = pd.DataFrame({"analysis": ["conditional on t*"] * 3 + ["primary"], "group": ["A", "B", "C", "A"],
                         "label": ["clearly material", NO_DEATH_BEFORE_T_STAR, "described, not labeled (smallest group)",
                                   "not material"]})
    note = stability_note(st, bias)
    assert "reaches 20 patients (A: about 3 months; B: under a month; C: about 13 months)" in note
    assert "A death came at or before t* in A, so for it the curves conditional on surviving to t* are co-primary" in note
    assert f"No death came before t* in B, so their \"conditional on t*\" rows are described (\"{NO_DEATH_BEFORE_T_STAR}\")" in note
    assert "C stays described, as in every other analysis" in note
    assert "The corrected risk set of D never reaches 20, so there is no t*" in note
    assert not any(str(n) in note for n in (7, 8, 9))           # how many deaths came before t* is never printed


def test_several_groups_are_named_as_in_a_sentence():
    st = pd.DataFrame({"group": ["A", "B", "C"], "t_star_days": [40.0, 50.0, 60.0], "co_primary": [False] * 3,
                       "deaths_by_t_star": [0, 0, 0]})
    bias = pd.DataFrame({"analysis": ["conditional on t*"] * 3, "group": ["A", "B", "C"],
                         "label": [NO_DEATH_BEFORE_T_STAR] * 3})
    assert "No death came before t* in A, B and C, so their" in stability_note(st, bias)


def test_a_run_without_the_stability_table_has_no_stability_note():
    results = SimpleNamespace(has=lambda name: False)
    assert Results.stability_explained(results, pd.DataFrame()) is None


def test_the_quasi_independence_note_names_what_couldnt_be_assessed():
    tau = pd.DataFrame({"estimator": ["MB", "MB", "IPW2", "IPW2"], "group": ["All patients", "A", "All patients", "A"],
                        "flagged": [False, True, False, None], "tau_note": ["", "", "", "no standard error, so no interval"]})
    note = Results.qi_explained(SimpleNamespace(qi=SimpleNamespace(id="SA6")), tau)
    assert note.startswith("SA6, the quasi-independence check") and "each estimator the settings name (MB, IPW2)" in note
    assert "Not assessed, so neither flagged nor cleared: IPW2 for A (no standard error, so no interval)." in note
    assert "transformation-model estimator for dependent truncation" in note and "which no label reads" in note


def test_every_assessed_tau_leaves_no_not_assessed_clause():
    tau = pd.DataFrame({"estimator": ["MB"], "group": ["All patients"], "flagged": [False], "tau_note": [""]})
    note = Results.qi_explained(SimpleNamespace(qi=SimpleNamespace(id="SA6")), tau)
    assert "the MB estimator" in note and "Not assessed" not in note


def test_the_dataset_version_is_the_releases_own_name():
    # The adapter's cohort id (nsclc_v2.0) is internal; the attribution names the release as GENIE does.
    bare = genie_bpc.profile()
    assert genie_bpc.with_release(bare, "nsclc_v2.0").attribution["version"] == \
        "GENIE BPC NSCLC v2.0-public (Synapse syn27056697)"
    assert genie_bpc.with_release(bare, "crc_v2.0").attribution["version"] == \
        "GENIE BPC CRC v2.0-public (Synapse syn30991637)"
