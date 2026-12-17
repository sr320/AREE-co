from pathlib import Path

import pandas as pd
import pytest
import yaml

from aree.reporting.site_findings import QUERY_PARQUET_COLUMNS, load_findings, real_card, write_query_parquet
from scripts.build_site import md_table, load_registry

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def findings():
    studies = {s['study_id']: s for s in (yaml.safe_load(p.read_text()) for p in (ROOT / 'registry/studies').glob('*.yaml'))}
    return studies, load_findings(ROOT, studies)


def test_real_findings_do_not_use_simulated_data_or_global_rankings(findings):
    studies, (evidence, summaries, selected) = findings
    assert len(evidence) == 1001943
    assert len(summaries) == 68
    assert len(selected) == 522
    assert selected.study_id.nunique() == 53
    # Each study features ten findings, or all of them when fewer reach FDR < 0.05.
    sizes = selected.groupby('study_id').size()
    assert sizes.le(10).all()
    few = {'CGIG_TIREPARTICLE_RNASEQ_PRJNA856813': 8, 'POCH_SSWD_RNASEQ_PRJNA934423': 4}
    assert sizes.drop(list(few)).eq(10).all()
    assert sizes[list(few)].to_dict() == few
    assert all(not studies[study]['data_availability']['status'].startswith('simulated') for study in evidence.study_id.unique())
    assert 'score' not in selected
    assert 'CGIG_OA_RNASEQ_PRJNA1196326' not in set(evidence.study_id)
    assert 'AAMU_BURIAL_RNASEQ_PRJNA1437503' not in set(evidence.study_id)
    assert 'PPEC_BURIAL_RNASEQ_PRJNA1197689' not in set(evidence.study_id)
    assert 'CCHO_AZAMETHIPHOS_RNASEQ_PRJNA743852' not in set(evidence.study_id)


def test_significance_counts_and_selection_match_underlying_evidence(findings):
    _, (evidence, summaries, selected) = findings
    for row in summaries.itertuples(index=False):
        group = evidence[evidence.study_id == row.study_id]
        assert row.records == len(group)
        if group.empty or pd.isna(row.significant):
            continue
        significant = group[group.adjusted_p_value < 0.05]
        assert row.significant == len(significant)
        assert row.higher == significant.effect_size.gt(0).sum()
        assert row.lower == significant.effect_size.lt(0).sum()
        top = selected[selected.study_id == row.study_id]
        assert top.adjusted_p_value.lt(0.05).all()
        assert top.adjusted_p_value.is_monotonic_increasing
        assert set(top.feature_id_standardized).issubset(set(significant.feature_id_standardized))


def test_exploratory_selection_ignores_nominal_significance(tmp_path):
    study_id = 'CGIG_SYNTHETIC_TANK_TEST'
    study = {
        'study_id': study_id,
        'accessions': {'bioproject': 'PRJNA000001'},
        'stressor_class': 'ocean_acidification_pH',
        'phenotype_direction': 'Response only',
        'biological_replication': '20 oysters across 4 tanks',
        'experimental_treatment': 'Acidified',
        'control_condition': 'Control',
        'sample_size': 20,
        'data_availability': {'status': 'public_raw_aree_reanalysis_complete'},
        'limitations': ['Tank clustering unmodeled'],
    }
    (tmp_path / 'data/harmonized').mkdir(parents=True)
    pd.DataFrame([
        {
            'study_id': study_id,
            'feature_id_standardized': f'NCBI:GeneID:{i}',
            'effect_size': 0.5 if i == 1 else (3.0 - 0.1 * i),
            'effect_size_type': 'log2_fold_change',
            'standard_error': 0.2,
            'p_value': 1e-12 if i == 1 else 0.5,
            'adjusted_p_value': 1e-10 if i == 1 else 0.8,
            'sample_size': 20,
            'sample_comparison': 'acidified_vs_control',
            'phenotype': 'acidification_tolerance',
            'stressor': 'ocean_acidification_pH',
            'tissue': 'whole_organism',
            'life_stage': 'juvenile',
            'resilience_classification': 'environmental_exposure',
            'mapping_confidence': 'exact',
            'quality_flags': 'raw_reanalysis;exploratory_tank_clustering_unmodeled',
            'source_file': 'data/processed/test.tsv',
            'input_checksum': 'abc',
            'genome_assembly': 'GCF_963853765.1',
            'annotation_version': 'RS_2024_06',
            'workflow_version': '0.1.0',
        }
        for i in range(1, 13)
    ]).to_csv(tmp_path / 'data/harmonized' / f'{study_id}.tsv', sep='\t', index=False)

    evidence, summaries, selected = load_findings(tmp_path, {study_id: study})
    row = summaries.set_index('study_id').loc[study_id]
    assert pd.isna(row.significant)
    top = selected[selected.study_id == study_id]
    assert len(top) == 10
    # Gene 1 has tiny nominal padj (1e-10) but small effect (0.5), so it must not beat larger effects.
    assert 'NCBI:GeneID:1' not in set(top.feature_id_standardized)
    assert top.selection_basis.str.contains('nominal FDR not used').all()
    card = real_card(top.iloc[0].feature_id_standardized, evidence[evidence.feature_id_standardized == top.iloc[0].feature_id_standardized], {study_id: study}, md_table)
    assert 'nominal only' in card


def test_real_card_preserves_all_observations_and_shared_control_caveats(findings):
    studies, (evidence, _, selected) = findings
    feature = 'NCBI:GeneID:105327837'
    assert feature in set(selected.feature_id_standardized)
    rows = evidence[evidence.feature_id_standardized == feature]
    card = real_card(feature, rows, studies, md_table)
    for study in rows.study_id:
        assert study in card
        assert studies[study]['biological_replication'] in card
    assert 'share a reference group' in card
    assert 'No cross-study score or pooled effect' in card
    assert 'SHA-256' in card
    assert 'nominal only' not in card
    assert len(rows) == len(evidence[evidence.feature_id_standardized == feature])


def test_query_parquet_preserves_every_record_and_caveat(findings, tmp_path):
    pytest.importorskip('pyarrow')
    studies, (evidence, _, _) = findings
    assert write_query_parquet(tmp_path, evidence, studies)
    table = pd.read_parquet(tmp_path / 'downloads/aree_evidence.parquet')
    assert list(table.columns) == QUERY_PARQUET_COLUMNS
    assert len(table) == len(evidence)
    assert (table.study_id == evidence.study_id).all()
    assert (table.effect_size == evidence.effect_size.astype(float)).all()
    assert (table.bioproject == evidence.study_id.map(lambda s: studies[s]['accessions']['bioproject'])).all()
    exploratory = table[table.inference_status.str.startswith('Exploratory')]
    assert exploratory.empty
    assert table.quality_flags.notna().all()
    assert 'score' not in table.columns


def test_build_rejects_stale_sample_metadata(findings):
    studies, _ = findings
    studies = dict(studies)
    study = 'CGIG_HAB_RNASEQ_PRJEB18614'
    studies[study] = dict(studies[study], sample_size=26)
    with pytest.raises(ValueError, match='final sample count'):
        load_findings(ROOT, studies)


def test_site_rejects_stale_registry_csv(tmp_path, monkeypatch):
    import shutil
    import scripts.build_site as site

    shutil.copytree(ROOT / 'registry', tmp_path / 'registry')
    path = tmp_path / 'registry/study_registry.csv'
    registry = pd.read_csv(path)
    registry.loc[0, 'quality_control_status'] = 'stale metadata'
    registry.to_csv(path, index=False)
    monkeypatch.setattr(site, 'ROOT', tmp_path)
    with pytest.raises(ValueError, match='Registry CSV is stale'):
        load_registry()


def test_site_build_writes_forest_plots_and_export_artifacts(tmp_path):
    from scripts.build_site import build

    out = build(tmp_path / '_site_src')
    plots = list((out / 'evidence_cards' / 'plots').glob('*.svg'))
    synth_plots = list((out / 'synthesis_plots').glob('*.svg'))
    assert plots
    assert synth_plots
    assert (out / 'downloads' / 'exports' / 'schema.sql').exists()
    assert (out / 'downloads' / 'exports' / 'aree_catalog.jsonld').exists()
    sample_card = next((out / 'evidence_cards').glob('NCBI_*.md'))
    assert '(plots/' in sample_card.read_text()


def test_compact_evidence_holds_the_same_values_in_far_less_memory(findings):
    studies, (evidence, _, _) = findings
    compact, _, _ = load_findings(ROOT, studies, compact=True)
    assert list(compact) == list(evidence)
    for name in evidence:
        assert compact[name].isna().equals(evidence[name].isna())
        present = evidence[name].notna()
        assert (compact[name][present].astype(object) == evidence[name][present].astype(object)).all()
    assert compact.memory_usage(deep=True).sum() < 0.2 * evidence.memory_usage(deep=True).sum()
