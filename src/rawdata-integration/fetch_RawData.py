import numpy as np
import sys
import gc
from datetime import datetime
import warnings
from collections import defaultdict
import time
import math

warnings.filterwarnings('ignore')

# Logic Summary:
# Memory-efficient streaming script for massive bio-data integration.
# Replaces all visual symbols (stars) with text-only status labels.

# ========== Required Columns ==========
NEEDED_COLS = frozenset({
    'target_uniprot_id', 'molecular_smiles',
    'drug_name', 'ligand_name',
    'drug_inchikey', 'ligand_inchikey', 'standard_inchi_key',
    'target_uniprot_name', 'target_name', 'target_pref_name',
    'ki_nm', 'ic50_nm', 'ec50_nm',
    'standard_type', 'standard_value', 'standard_units',
    'pchembl_value', 'confidence_score',
    'drug_status', 'max_phase',
})

# ========== Data Source Bit Flags ==========
_SRC_DRUGBANK  = 1
_SRC_BINDINGDB = 2
_SRC_CHEMBL    = 4
_SRC_FLAG = {'DrugBank': _SRC_DRUGBANK, 'BindingDB': _SRC_BINDINGDB, 'ChEMBL': _SRC_CHEMBL}
_SRC_NAMES = [(1, 'DrugBank'), (2, 'BindingDB'), (4, 'ChEMBL')]

def flags_to_str(flags):
    return ','.join(name for bit, name in _SRC_NAMES if flags & bit)

# ========== Compact Accumulator ==========
class AccEntry:
    __slots__ = (
        'src_flags', 'compound_name', 'inchikey', 'target_name',
        'ki_sum', 'ki_n', 'ic50_sum', 'ic50_n', 'ec50_sum', 'ec50_n',
        'pchembl', 'confidence', 'dev_phase', 'has_drug_status',
    )

    def __init__(self):
        self.src_flags = 0
        self.compound_name = None
        self.inchikey = None
        self.target_name = None
        self.ki_sum = 0.0;   self.ki_n = 0
        self.ic50_sum = 0.0; self.ic50_n = 0
        self.ec50_sum = 0.0; self.ec50_n = 0
        self.pchembl = None
        self.confidence = None
        self.dev_phase = None
        self.has_drug_status = False

# ========== Utility Functions ==========

def safe_float(val):
    if val is None or val == '':
        return float('nan')
    try:
        if isinstance(val, str):
            cleaned = ''.join(c for c in val if c in '0123456789.eE+-')
            if not cleaned or cleaned in ['.', 'e', 'E', '+', '-']:
                return float('nan')
            num = float(cleaned)
        else:
            num = float(val)
        return num if num > 0 else float('nan')
    except (ValueError, TypeError, OverflowError):
        return float('nan')

def convert_to_nm(value_str, unit_str):
    val = safe_float(value_str)
    if math.isnan(val):
        return float('nan')
    try:
        unit = str(unit_str).lower().strip() if unit_str else ''
        if any(x in unit for x in ['nm', 'nanomolar']):
            return val
        elif any(x in unit for x in ['um', 'μm', 'micromolar']):
            return val * 1000
        elif any(x in unit for x in ['mm', 'millimolar']):
            return val * 1e6
        elif 'm' in unit and not any(x in unit for x in ['milli', 'micro', 'nano']):
            return val * 1e9
    except Exception:
        pass
    return float('nan')

def get_first_valid(*values):
    for v in values:
        if v is not None and str(v).strip() != '':
            return v
    return None

def read_header(path):
    with open(path) as f:
        return f.readline().rstrip("\n").split("\t")

def stream_rows(path, needed_cols):
    for enc in ['utf-8', 'latin-1']:
        try:
            with open(path, encoding=enc, errors='replace') as f:
                header = f.readline().rstrip("\n").split("\t")
                col_map = [(i, c) for i, c in enumerate(header) if c in needed_cols]
                for line in f:
                    values = line.rstrip("\n").split("\t")
                    row = {}
                    for i, c in col_map:
                        if i < len(values):
                            v = values[i].strip()
                            if v:
                                row[c] = v
                    yield row
            return
        except UnicodeDecodeError:
            continue
    raise Exception(f"All encoding attempts failed: {path}")

def fmt_val(v):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return 'N/A'
    if isinstance(v, float):
        return f'{v:.3f}'
    return str(v)

# ========== Core Logic ==========

def load_data(file_source_pairs):
    accumulators = {}
    load_stats = {}

    for path, src in file_source_pairs:
        print(f"\n📥 [{src}] Streaming '{path}' ...", flush=True)
        try:
            src_flag = _SRC_FLAG[src]
            original_count = 0
            kept_count = 0
            missing_uniprot = 0
            missing_smiles = 0
            missing_both = 0
            missing_any = 0

            for row in stream_rows(path, NEEDED_COLS):
                original_count += 1
                uid = row.get('target_uniprot_id')
                smiles = row.get('molecular_smiles')
                
                if not uid: missing_uniprot += 1
                if not smiles: missing_smiles += 1
                if not uid and not smiles: missing_both += 1
                
                if not uid or not smiles:
                    missing_any += 1
                    continue

                kept_count += 1
                key = (uid, smiles)
                acc = accumulators.get(key)
                if acc is None:
                    acc = AccEntry()
                    accumulators[key] = acc

                acc.src_flags |= src_flag
                if acc.compound_name is None:
                    acc.compound_name = get_first_valid(row.get('drug_name'), row.get('ligand_name'))
                if acc.inchikey is None:
                    acc.inchikey = get_first_valid(row.get('drug_inchikey'), row.get('ligand_inchikey'), row.get('standard_inchi_key'))
                if acc.target_name is None:
                    acc.target_name = get_first_valid(row.get('target_uniprot_name'), row.get('target_name'), row.get('target_pref_name'))

                # Activity Processing
                if src == 'BindingDB':
                    for attr_s, attr_n, col in (('ki_sum', 'ki_n', 'ki_nm'), ('ic50_sum', 'ic50_n', 'ic50_nm'), ('ec50_sum', 'ec50_n', 'ec50_nm')):
                        val = safe_float(row.get(col))
                        if not math.isnan(val):
                            setattr(acc, attr_s, getattr(acc, attr_s) + val)
                            setattr(acc, attr_n, getattr(acc, attr_n) + 1)
                elif src == 'ChEMBL':
                    std_type = (row.get('standard_type') or "").upper()
                    for act_tag, attr_s, attr_n in (('KI', 'ki_sum', 'ki_n'), ('IC50', 'ic50_sum', 'ic50_n'), ('EC50', 'ec50_sum', 'ec50_n')):
                        if act_tag in std_type:
                            converted = convert_to_nm(row.get('standard_value'), row.get('standard_units'))
                            if not math.isnan(converted):
                                setattr(acc, attr_s, getattr(acc, attr_s) + converted)
                                setattr(acc, attr_n, getattr(acc, attr_n) + 1)

                if acc.pchembl is None:
                    pv = safe_float(row.get('pchembl_value'))
                    if not math.isnan(pv): acc.pchembl = pv
                if acc.confidence is None:
                    try: acc.confidence = float(row.get('confidence_score'))
                    except: pass
                
                ds = (row.get('drug_status') or "").lower()
                if ds:
                    acc.has_drug_status = True
                    if 'approved' in ds: acc.dev_phase = 4.0
                    elif any(kw in ds for kw in ['experimental', 'investigational']): acc.dev_phase = 1.0
                if acc.dev_phase is None and not acc.has_drug_status:
                    mpv = safe_float(row.get('max_phase'))
                    if not math.isnan(mpv): acc.dev_phase = mpv

                if original_count % 500000 == 0:
                    print(f"   Processed {original_count:,} rows, Unique Pairs {len(accumulators):,}", flush=True)

            load_stats[src] = {
                'original': original_count, 'after_clean': kept_count,
                'missing_uniprot': missing_uniprot, 'missing_smiles': missing_smiles,
                'missing_both': missing_both, 'missing_any': missing_any
            }
            gc.collect()

        except Exception as e:
            print(f"\n❌ [{src}] Load Error: {str(e)}")
            sys.exit(1)

    return accumulators, load_stats

# ========== Scoring & Writing ==========

def score_and_write(accumulators, output_path, output_columns):
    weights = {'p_activity': 0.50, 'source_count': 0.05, 'max_confidence': 0.15, 'max_phase': 0.10, 'activity_count': 0.10, 'max_pchembl': 0.10}
    n = len(accumulators)
    if n == 0: return 0, 0, 0, [], {}

    keys = list(accumulators.keys())
    metrics = {name: np.zeros(n, dtype=np.float32) for name in weights}

    for i, key in enumerate(keys):
        acc = accumulators[key]
        metrics['source_count'][i] = bin(acc.src_flags).count('1')
        act_count, min_act = 0, float('inf')
        for s, c in ((acc.ki_sum, acc.ki_n), (acc.ic50_sum, acc.ic50_n), (acc.ec50_sum, acc.ec50_n)):
            if c > 0:
                mean_v = s / c
                act_count += 1
                if mean_v < min_act: min_act = mean_v
        metrics['activity_count'][i] = act_count
        if act_count > 0 and min_act > 0: metrics['p_activity'][i] = -math.log10(min_act)
        metrics['max_confidence'][i] = acc.confidence or 0.0
        metrics['max_phase'][i] = acc.dev_phase or 1.0
        metrics['max_pchembl'][i] = acc.pchembl or 0.0

    score = np.zeros(n, dtype=np.float32)
    for metric_name, weight in weights.items():
        arr = metrics[metric_name]
        valid = arr[~np.isnan(arr)]
        if len(valid) > 0:
            cap = float(np.percentile(valid, 95))
            clipped = np.clip(arr, -np.inf, cap)
            mx, mn = float(clipped.max()), float(clipped.min())
            if mx > mn: score += ((clipped - mn) / (mx - mn)) * weight * 100
    
    score = np.clip(score, 0, 100)
    sorted_indices = np.argsort(-score)

    bins = [0, 20, 40, 60, 80, 100]
    # Replaced Star Symbols with Text Labels
    labels = ["Level 1 (Validation Required)", "Level 2 (Low Confidence)", "Level 3 (Medium Confidence)", 
              "Level 4 (High Confidence)", "Level 5 (Extreme Confidence)"]

    level_counts = defaultdict(int)
    top5_info = []
    
    with open(output_path, 'w', encoding='utf-8-sig') as f:
        f.write('\t'.join(output_columns) + '\n')
        buf = []
        for rank, idx in enumerate(sorted_indices):
            key = keys[idx]
            acc = accumulators.pop(key)
            s = round(float(score[idx]), 2)
            level = labels[0]
            for j in range(len(bins)-1):
                if bins[j] <= s <= bins[j+1]:
                    level = labels[j]
                    break
            level_counts[level] += 1
            
            if rank < 5:
                top5_info.append({'id': key[0], 'name': acc.compound_name, 'score': s, 'level': level})

            row = [key[0], key[1], flags_to_str(acc.src_flags), fmt_val(acc.compound_name), fmt_val(acc.inchikey), fmt_val(acc.target_name),
                   fmt_val(acc.ki_sum/acc.ki_n if acc.ki_n else None), fmt_val(acc.ic50_sum/acc.ic50_n if acc.ic50_n else None),
                   fmt_val(acc.ec50_sum/acc.ec50_n if acc.ec50_n else None), fmt_val(acc.pchembl), fmt_val(acc.confidence),
                   fmt_val(acc.dev_phase), f'{s:.3f}', level] + [f'{metrics[m][idx]:.3f}' for m in ['p_activity', 'source_count', 'max_confidence', 'max_phase', 'activity_count', 'max_pchembl']]
            buf.append('\t'.join(row))
            if len(buf) >= 10000:
                f.write('\n'.join(buf) + '\n')
                buf = []
        if buf: f.write('\n'.join(buf) + '\n')

    return n, float(score.max()), float(score.mean()), top5_info, level_counts

# ========== Execution ==========

if __name__ == "__main__":
    t_start = time.time()
    print("=" * 70 + "\n💊 Integrated Scoring System (Text-Only Mode)\n" + "=" * 70)

    files = [("./drugbank_uniprot_smiles.tsv", 'DrugBank'), ("./bindingdb_uniprot_smiles.tsv", 'BindingDB'), ("./chembl_uniprot_smiles.tsv", 'ChEMBL')]
    accumulators, stats = load_data(files)

    # output = f'integrated_core_scored_{datetime.now().strftime("%Y%m%d_%H%M%S")}.tsv'
    output = f'integrated_core_scored_{datetime.now().strftime("%Y%m%d")}.tsv'
    cols = ['target_uniprot_id', 'molecular_smiles', 'source_databases', 'compound_name', 'inchikey', 'target_name', 'ki_value_nM', 'ic50_value_nM', 'ec50_value_nM', 'pchembl_value', 'confidence_score', 'development_phase', 'composite_score', 'confidence_level', 'p_activity', 'source_count', 'max_confidence', 'max_phase', 'activity_count', 'max_pchembl']

    total, mx, avg, top5, levels = score_and_write(accumulators, output, cols)

    print("\n" + "=" * 70 + "\n📊 Final Integration Report\n" + "=" * 70)
    print(f"• Output File: {output}\n• Unique Pairs: {total:,}\n• Max Score: {mx:.1f} | Average: {avg:.1f}")
    
    if total > 0:
        print("\n🏆 Top 5 High-Priority Pairs:")
        for r in top5:
            print(f"   - {r['id']:12s} | {str(r['name'])[:20]:20s} | {r['score']:5.1f} pts | {r['level']}")
        
        print("\n📈 Confidence Level Distribution:")
        for lbl in reversed(["Level 1 (Validation Required)", "Level 2 (Low Confidence)", "Level 3 (Medium Confidence)", "Level 4 (High Confidence)", "Level 5 (Extreme Confidence)"]):
            cnt = levels.get(lbl, 0)
            pct = (cnt/total*100) if total > 0 else 0
            print(f"   {lbl:35s} : {'#' * int(pct/2)} {cnt:,} ({pct:.1f}%)")

    print("\n" + "=" * 70 + f"\n⏰ Process Completed in {time.time()-t_start:.1f}s\n" + "=" * 70)