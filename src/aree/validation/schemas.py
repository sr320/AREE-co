import json
from pathlib import Path

import jsonschema
import yaml

from aree.paths import package_path, root_path


CONTROLLED_VOCABULARIES = (
    ("assay_type", "assays.yaml", "assays"),
    ("phenotype", "phenotypes.yaml", "phenotypes"),
    ("stressor_class", "stressors.yaml", "stressors"),
)


# Fields of the optional `priming` block, the vocabulary each draws on, and
# whether null is allowed.
PRIMING_VOCABULARIES = (
    ("design", "priming.yaml", "priming_designs", False),
    ("contrast", "priming.yaml", "priming_contrasts", False),
    ("reported_effect", "priming.yaml", "priming_effects", False),
    ("priming_stressor", "stressors.yaml", "stressors", False),
    ("challenge_stressor", "stressors.yaml", "stressors", True),
)


def load_schema(name):
    with package_path("schemas", name).open() as handle:
        return json.load(handle)


def load_yaml(path):
    with Path(path).open() as handle:
        return yaml.safe_load(handle)


def load_controlled_vocabularies():
    vocab_dir = root_path("registry", "controlled_vocabularies")
    if not vocab_dir.is_dir():
        return {}
    vocabularies = {}
    for field, filename, key in CONTROLLED_VOCABULARIES:
        path = vocab_dir / filename
        if path.is_file():
            vocabularies[field] = set(load_yaml(path).get(key, []))
    return vocabularies


def load_priming_vocabularies():
    vocab_dir = root_path("registry", "controlled_vocabularies")
    if not vocab_dir.is_dir():
        return {}
    vocabularies = {}
    for field, filename, key, _nullable in PRIMING_VOCABULARIES:
        path = vocab_dir / filename
        if path.is_file():
            vocabularies[field] = set(load_yaml(path).get(key, []))
    return vocabularies


def validate_priming(priming, study_id):
    if priming is None:
        return
    nullable = {field: allow_null for field, _f, _k, allow_null in PRIMING_VOCABULARIES}
    for field, allowed in load_priming_vocabularies().items():
        value = priming.get(field)
        if value is None and nullable[field]:
            continue
        if value not in allowed:
            raise ValueError(
                "Invalid priming.{} {!r} in {}; allowed values: {}".format(
                    field, value, study_id, ", ".join(sorted(allowed))
                )
            )
    if priming.get("design") == "cross_stress" and priming.get("priming_stressor") == priming.get("challenge_stressor"):
        raise ValueError(
            "priming.design cross_stress in {} needs different priming and challenge stressors".format(study_id)
        )
    if priming.get("contrast") == "primed_vs_unprimed_after_challenge" and priming.get("challenge_stressor") is None:
        raise ValueError(
            "priming.contrast primed_vs_unprimed_after_challenge in {} needs a challenge_stressor".format(study_id)
        )


def validate_study_file(path, check_filename=True):
    path = Path(path)
    data = load_yaml(path)
    jsonschema.Draft7Validator(load_schema("study.schema.json")).validate(data)
    if check_filename and path.stem != data["study_id"]:
        raise ValueError(
            "Study filename {!r} does not match study_id {!r}".format(path.name, data["study_id"])
        )
    for field, allowed in load_controlled_vocabularies().items():
        if data[field] not in allowed:
            raise ValueError(
                "Invalid {} {!r} in {}; allowed values: {}".format(
                    field, data[field], data["study_id"], ", ".join(sorted(allowed))
                )
            )
    validate_priming(data.get("priming"), data["study_id"])
    return data


def validate_evidence_records(records):
    validator = jsonschema.Draft7Validator(load_schema("evidence.schema.json"))
    for record in records:
        validator.validate(record)
    return True

