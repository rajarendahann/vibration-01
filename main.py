import os
import sys
import json
import statistics
import bisect
import math

def classify(timestamps, values):
    n = len(timestamps)
    if n < 4:
        return {"label": "insufficient_data", "onset_time": None}
    
    # Sort points by timestamp (O(n log n))
    pts = sorted(zip(timestamps, values), key=lambda x: x[0])
    ts = [p[0] for p in pts]
    vals = [p[1] for p in pts]
    
    # 1. floor_threshold(vals)
    pos_sorted = sorted([v for v in vals if v > 0])
    thr = None
    if len(pos_sorted) >= 2:
        max_ratio = 0.0
        best_pair = None
        for i in range(len(pos_sorted) - 1):
            v1 = pos_sorted[i]
            v2 = pos_sorted[i+1]
            if v1 > 0:
                ratio = v2 / v1
                if ratio > max_ratio:
                    max_ratio = ratio
                    best_pair = (v1, v2)
        if max_ratio >= 3.0 and best_pair is not None:
            thr = math.sqrt(best_pair[0] * best_pair[1])
            
    # 2. low[i]
    low = [(thr is not None and v < thr) for v in vals]
    
    # 3. Walk contiguous runs of low readings
    inactive = [False] * n
    i = 0
    while i < n:
        if low[i]:
            start = i
            while i < n and low[i]:
                i += 1
            end = i - 1
            has_before = False
            j = start - 1
            while j >= 0 and (ts[start] - ts[j]) <= 5.0:
                if not low[j]:
                    has_before = True
                    break
                j -= 1
            
            has_after = False
            j = end + 1
            while j < n and (ts[j] - ts[end]) <= 5.0:
                if not low[j]:
                    has_after = True
                    break
                j += 1
                
            if not (has_before and has_after):
                for k in range(start, end + 1):
                    inactive[k] = True
        else:
            i += 1
            
    # 4. active readings: all non-low readings plus glitches
    active_indices = [i for i in range(n) if not inactive[i]]
    baseline_indices = [i for i in range(n) if not low[i]]
    
    bt = [ts[i] for i in baseline_indices]
    bv = [vals[i] for i in baseline_indices]
    m = len(bv)
    
    active_ts = [ts[i] for i in active_indices]
    active_vals = [vals[i] for i in active_indices]
    
    if len(active_vals) < 15 or (active_ts[-1] - active_ts[0]) < 14.0 or m < 15:
        return {"label": "insufficient_data", "onset_time": None}
        
    # 5. Early window
    t_first_b = bt[0]
    K = 0
    for t in bt:
        if t <= t_first_b + 14.0:
            K += 1
        else:
            break
    K = max(K, 15)
    K = min(K, m)
    early = bv[:K]
    
    L0 = statistics.median(early)
    resid = sorted([abs(v - L0) for v in early])
    mraw = statistics.median(resid)
    
    cut_trim = L0 + 2 * mraw
    kept = [v for v in early if v <= cut_trim]
    base_clean = statistics.median(kept) if len(kept) >= 5 else L0
    
    kept_resid = [r for r in resid if r <= 1.5 * mraw]
    if len(kept_resid) >= 5:
        sig = 1.4826 * statistics.median(kept_resid)
    else:
        sig = 1.4826 * mraw
        
    # Bimodality
    early_sorted = sorted(early)
    max_early_ratio = 0.0
    split_idx = -1
    for i in range(len(early_sorted) - 1):
        v1 = early_sorted[i]
        v2 = early_sorted[i+1]
        if v1 > 0:
            ratio = v2 / v1
            if ratio > max_early_ratio:
                max_early_ratio = ratio
                split_idx = i
                
    bimodal = False
    base = L0
    thresh_hi = base_clean + max(1.9 * sig, 0.12 * base_clean)
    if max_early_ratio >= 1.8 and split_idx != -1:
        low_side = early_sorted[:split_idx+1]
        high_side = early_sorted[split_idx+1:]
        if len(low_side) >= 3 and len(high_side) >= 3:
            bimodal = True
            base = statistics.median(high_side)
            mad_hi = statistics.median([abs(v - base) for v in high_side])
            thresh_hi = base + max(3.0 * mad_hi, 0.15 * base)
        
    fall_lv = base_clean + 0.16 * base_clean
    
    # 6. Departure scan over baseline indices idx=1..m-1
    t_end = bt[-1]
    dep = None
    
    for idx in range(1, m):
        v = bv[idx]
        if v <= thresh_hi:
            continue
            
        t_target = bt[idx] - 20.0
        j_left = bisect.bisect_left(bt, t_target)
        j_left = max(0, min(j_left, idx - 1))
        prev_win = bv[j_left:idx]
        
        if not prev_win:
            continue
            
        if len(prev_win) < 4:
            q90 = max(prev_win)
        else:
            q_vals = statistics.quantiles(prev_win, n=10)
            q90 = q_vals[8]
            
        if v <= q90 + max(0.5 * sig, 0.05 * base):
            continue
            
        at_end = (bt[idx] >= t_end - 12.0)
        
        j_right_start = idx + 1
        j_right_end = bisect.bisect_right(bt, bt[idx] + 5.0)
        nxt = bv[j_right_start:j_right_end]
        
        if at_end:
            if len(nxt) < 2 or statistics.median(nxt) < v - 0.15 * (v - base):
                continue
        else:
            if len(nxt) < 4 or statistics.median(nxt) < v - 0.15 * (v - base):
                continue
                
        w14_start = idx
        w14_end = bisect.bisect_left(bt, bt[idx] + 14.0)
        w14 = bv[w14_start:w14_end]
        
        if at_end:
            if not w14 or statistics.median(w14) <= thresh_hi:
                continue
        else:
            if len(w14) < 6 or statistics.median(w14) <= thresh_hi:
                continue
                
        if not bimodal:
            if min(w14) < fall_lv and w14[-1] >= fall_lv:
                continue
                
        dep = idx
        break
        
    if dep is None:
        return {"label": "no_change", "onset_time": None}
        
    # 8. Confirmation using ACTIVE readings (glitches included)
    t_dep = bt[dep]
    pre_act = [t for t in active_ts if t < t_dep]
    post_act = [t for t in active_ts if t >= t_dep]
    
    if len(pre_act) < 6 or (pre_act[-1] - pre_act[0]) < 10.0:
        return {"label": "insufficient_data", "onset_time": None}
    if len(post_act) < 7 or (post_act[-1] - post_act[0]) < 14.0:
        return {"label": "insufficient_data", "onset_time": None}
        
    # 9. Classification on post-onset baseline readings pv = bv[dep:], q = len(pv)
    pv = bv[dep:]
    q = len(pv)
    if q < 5:
        return {"label": "insufficient_data", "onset_time": None}
        
    M = statistics.median(pv[q//3 : max(q//3+1, 2*q//3)])
    F = statistics.median(pv[max(3, 3*q//4):])
    peak = max(pv)
    
    recovered = (F < base + 0.6 * (peak - base)) and (F < 0.7 * peak)
    if recovered and peak > thresh_hi:
        label = "spike_recovery"
    else:
        rising = (F > M * 1.12) or (F > M + max(3.0 * sig, 0.06 * M))
        label = "sustained_rise" if rising else "step_stable"
        
    # 10. onset_time
    onset_time = bt[dep-1] if dep > 0 else bt[0]
    
    return {"label": label, "onset_time": onset_time}

def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    
    if not os.path.exists(input_dir):
        return
    in_files = [f for f in os.listdir(input_dir) if f.endswith(".in")]
    if not in_files:
        return
    filename = in_files[0]
    file_id = filename[:-3]
    in_path = os.path.join(input_dir, filename)
    
    with open(in_path, "r", encoding="utf-8") as f:
        data = json.load(f)
        
    timestamps = data.get("timestamps", [])
    values = data.get("values", [])
    
    result = classify(timestamps, values)
    
    os.makedirs(output_dir, exist_ok=True)
    out_path = os.path.join(output_dir, f"{file_id}.out")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(result, f)
        f.write("\n")

if __name__ == "__main__":
    main()
