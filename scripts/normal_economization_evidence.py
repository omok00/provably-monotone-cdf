"""Check the additional source-model evidence for the economized search."""
import json
import normal_chunk_search as search
ROOT=search.ROOT
PROOF=ROOT/'results/2026-11-11/economized-search-proof-validation.json'
LEAN=ROOT/'results/2026-11-11/economization-lean.json'

def validate(digest,validation_path,*,proof_path=PROOF):
    numerical=json.loads(validation_path.read_text())
    assert numerical['build_manifest_sha256']==digest
    assert len(numerical['checks'])==14 and len(numerical['additional_safety_checks'])==21
    residual=numerical['independent_residual_regressions']
    assert residual['cells']==27 and residual['point_checks']==459
    assert residual['max_residual_upper_over_host_bound']<=1
    assert residual['independent_oracle_precision']==1024 and residual['full_and_truncated_cells']
    cached=numerical['cached_recurrence_equivalence']
    assert {r['mode'] for r in cached}=={'normal','survival'} and len(cached)==2
    assert sum(r['cases'] for r in cached)==324
    assert sum(r['coefficient_checks'] for r in cached)==2538
    assert all(r['coefficient_values_and_zero_signs_identical'] and r['error_budgets_identical'] for r in cached)
    lean=json.loads(LEAN.read_text())
    assert lean['kernel_check_passed'] and lean['theorem_count']==3
    assert lean['no_admitted_proofs'] and lean['no_new_global_axioms']
    proof=json.loads(proof_path.read_text())
    assert proof['native_build_manifest_sha256']==digest
    assert proof['all_fonts_embedded'] and proof['pages']==3
    assert proof['fonts'] and all(f['embedded_bytes']>0 for f in proof['fonts'])
    assert proof['chebyshev_constants_exactly_verified']
    assert proof['uniform_error_model_checked_under_contracts']
    assert not proof['cpp_end_to_end_formally_verified'] and not proof['global_totality_proved']
    for path in (validation_path,LEAN):
        assert proof['evidence_sha256'][path.relative_to(ROOT).as_posix()]==search.sha(path)
    for report in (numerical,lean,proof):
        for name,h in report['source_sha256'].items():assert search.sha(ROOT/name)==h,name
    return {
        'native_build_manifest_sha256':digest,
        'proof_validation':proof_path.relative_to(ROOT).as_posix(),
        'proof_validation_sha256':search.sha(proof_path),
        'numerical_validation':validation_path.relative_to(ROOT).as_posix(),
        'numerical_validation_sha256':search.sha(validation_path),
        'lean_validation':LEAN.relative_to(ROOT).as_posix(),
        'lean_validation_sha256':search.sha(LEAN),
        'additional_lean_theorems':3,
        'pdf_sha256':search.sha(ROOT/'docs/NORMAL_ECONOMIZED_SEARCH.pdf'),
    }
