"""Studies that share a BioProject must share a dependence group, or say why they do not."""

from collections import defaultdict
from pathlib import Path

import pandas as pd
import yaml

from aree.groups import dependence_group

ROOT = Path(__file__).resolve().parents[1]
EXCEPTIONS = ROOT / "config" / "bioproject_dependence_exceptions.yaml"


def _groups_by_bioproject():
    by_bioproject = defaultdict(dict)
    for table in sorted((ROOT / "data" / "harmonized").glob("*.tsv")):
        rows = pd.read_csv(table, sep="\t", usecols=["study_id", "quality_flags"], dtype=str).drop_duplicates()
        for study_id, study_rows in rows.groupby("study_id"):
            # dependence_group ignores per-gene flags, so every row of a study must agree.
            groups = {dependence_group(study_id, flags) for flags in study_rows["quality_flags"]}
            assert len(groups) == 1, "{} has rows in several dependence groups".format(study_id)
            registry = yaml.safe_load((ROOT / "registry" / "studies" / "{}.yaml".format(study_id)).read_text())
            by_bioproject[registry["accessions"]["bioproject"]][study_id] = groups.pop()
    return by_bioproject


def test_studies_sharing_a_bioproject_share_a_dependence_group_or_a_recorded_reason():
    exceptions = {
        entry["bioproject"]: entry for entry in yaml.safe_load(EXCEPTIONS.read_text())["exceptions"]
    }
    split = {
        bioproject: studies for bioproject, studies in _groups_by_bioproject().items()
        if len(set(studies.values())) > 1
    }
    unexplained = sorted(set(split) - set(exceptions))
    assert not unexplained, (
        "Studies in these BioProjects are in different dependence groups, so they would count as "
        "independent replication: {}. Give them one dependence_group flag, or list them in {} with "
        "the reason their samples are disjoint.".format(
            {bioproject: split[bioproject] for bioproject in unexplained}, EXCEPTIONS.name)
    )
    stale = sorted(set(exceptions) - set(split))
    assert not stale, "Exceptions no longer needed: {}".format(stale)
    for bioproject, studies in split.items():
        entry = exceptions[bioproject]
        assert sorted(entry["study_ids"]) == sorted(studies), (
            "Exception for {} must name exactly its harmonized studies: {}".format(bioproject, sorted(studies))
        )
        assert len(entry["reason"].strip()) >= 40, "Exception for {} needs a real reason".format(bioproject)
