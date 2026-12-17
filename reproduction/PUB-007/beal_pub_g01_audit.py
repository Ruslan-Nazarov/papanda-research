#!/usr/bin/env python3
"""
Papanda Research — BEAL Publication Audit PUB-G01
=================================================
Reproducible structural, graph-theoretic, and quantitative audit of the claim
"10–15% of the proof was reduced by applying the methodology".

Scope & Methodology (fixed BEFORE counting):
- Primary target: Beal:thm:beal in Beal_main.tex.
- Three nested, strictly separated scopes (never mixing local & global denominators):
    L1       : Beal_main.tex only (boundary = Height [31], Windows [33], classical).
    L2       : Beal_main.tex + 31_Absolute_spectral_height.tex (boundary = Prices, Windows [33], classical).
    G_4paper : All 4 bundled OpenAI TeX papers (Beal + H31 + W33 + P00; boundary = external classical + unbundled companion papers Adelic/Geometry/ERH/Dedekind/abc).
  Beyond G_4paper (full openai/math family including unbundled preprints): NO_GLOBAL_METRIC.
  Proof-step length across the 4-paper corpus: NO_GLOBAL_STEP_METRIC (no common formal calculus / complete step trace).
- Graph S0: transitively reachable mathematical nodes (statements; definitions tracked separately)
  from Beal:thm:beal via internal \\ref/\\eqref (with non-section prose equation bridges) and
  cross-paper \\Hfull/\\Hlab, \\Wfull/\\Wlab, \\Pfull/\\Plab links.
- Graph S1_strict: S0 after ONLY unconditionally verified replacements (HA-C01/G01 v0.2, FOUND-G01/C01, FOUND-G02).
  Replacement nodes are EXPLICITLY COUNTED in N1 (never hidden behind the label "hook").
- Graph S1_cond: S1_strict + conditional / limit-regime replacements (C05 + G06, pending PUB-G02 audit).
- Graph S1_cand: S1_cond + unverified candidate Loop 4b (conditional on m0=1, pending PUB-G02 audit).
- Metrics separated cleanly:
    * Compression: Delta_N = N0 - N1, r_N = Delta_N / N0 (and likewise for unique edges E, call-site multiedges M, normalized TeX lines/tokens).
    * Coverage: fraction of original S0 nodes/lines touched (removed OR modified/reworked), strictly distinct from net compression.
- FIN/LIM audit on 31_Absolute_spectral_height.tex:
    * Checks statement-only syntactic FIN/LIM, statement+proof syntactic FIN/LIM, and transitive FIN/LIM.
    * Resolves the 45/12 vs 46/11 (=57) discrepancy against the actual 76-statement / 63-reachable source catalog.
"""

import hashlib
import json
import os
import re
from collections import Counter, defaultdict

SRC_DIR = "work/src_pack/BEAL_FOUND_SOURCE_PACK_v0.1/sources"
OUT_DIR = "work/pub_g01"
os.makedirs(OUT_DIR, exist_ok=True)

STMT_ENVS = {"theorem", "proposition", "lemma", "corollary", "claim"}
DEF_ENVS = {"definition", "convention", "notation", "construction"}
ALL_ENVS = STMT_ENVS | DEF_ENVS

PAPERS = [
    ("Beal_main.tex", "Beal"),
    ("31_Absolute_spectral_height.tex", "H31"),
    ("33_Erdos_Mollin_Walsh.tex", "W33"),
    ("Simultaneous_adelic_comparison.tex", "P00"),
]

UNBUNDLED_COMPANION_KEYS = {"Adelic", "Geometry", "ERH", "Dedekind", "abc"}

LIM_REGEX = re.compile(
    r"(\\lim\b|\\limsup\b|\\liminf\b|\\to\s*\\infty|tends to|sufficiently large|"
    r"asymptotic|arbitrarily small|for all sufficiently|in the limit|\bo\(1\))",
    re.I,
)


def normalize_tex(text: str):
    """Unified TeX normalization: strip % comments, collapse whitespace, count lines/tokens/chars."""
    norm_lines = []
    for raw in text.splitlines():
        # Strip unescaped % comments
        cleaned = re.sub(r"(?<!\\)%.*$", "", raw).strip()
        if cleaned:
            norm_lines.append(cleaned)
    joined = " ".join(norm_lines)
    joined = re.sub(r"\s+", " ", joined).strip()
    tokens = re.findall(r"\\[a-zA-Z@]+|[A-Za-z0-9_]+|[^\s]", joined)
    return {
        "raw_lines": len(text.splitlines()),
        "norm_lines": len(norm_lines),
        "norm_tokens": len(tokens),
        "norm_chars": len(joined),
    }


def parse_paper(filename: str, prefix: str):
    path = os.path.join(SRC_DIR, filename)
    with open(path, "r", encoding="utf-8") as f:
        lines = f.readlines()

    blocks, stack = [], []
    cur_sec, cur_subsec = "PREAMBLE", "TOP"
    line_sec = {}
    sec_labels = set()

    for idx, line in enumerate(lines, 1):
        m_sec = re.match(r"\s*\\section\*?\{([^}]*)\}", line)
        if m_sec:
            cur_sec = m_sec.group(1)
            cur_subsec = cur_sec
        m_sub = re.match(r"\s*\\subsection\*?\{([^}]*)\}", line)
        if m_sub:
            cur_subsec = m_sub.group(1)
        if m_sec or m_sub:
            chunk = "".join(lines[idx - 1 : min(idx + 2, len(lines))])
            for l in re.findall(r"\\label\{([^}]+)\}", chunk):
                sec_labels.add(l)
        line_sec[idx] = (cur_sec, cur_subsec)

        for m in re.finditer(r"\\(begin|end)\{([a-zA-Z0-9_*]+)\}", line):
            kind, env = m.group(1), m.group(2)
            if env in ALL_ENVS or env == "proof":
                if kind == "begin":
                    stack.append((env, idx, cur_sec))
                elif kind == "end" and stack and stack[-1][0] == env:
                    e0, s0, sec0 = stack.pop()
                    if not stack:
                        blocks.append(
                            {
                                "env": e0,
                                "start": s0,
                                "end": idx,
                                "sec": sec0,
                                "text": "".join(lines[s0 - 1 : idx]),
                            }
                        )

    in_block = set()
    for b in blocks:
        for ln in range(b["start"], b["end"] + 1):
            in_block.add(ln)

    nodes, l2o = {}, {}
    for b in blocks:
        if b["env"] != "proof":
            lbls = re.findall(r"\\label\{([^}]+)\}", b["text"])
            main_lbl = lbls[0] if lbls else f"UNLABELED_{b['env']}_L{b['start']}"
            nid = f"{prefix}:{main_lbl}"
            nodes[nid] = {
                "id": nid,
                "paper": prefix,
                "file": filename,
                "label": main_lbl,
                "env": b["env"],
                "kind": "stmt" if b["env"] in STMT_ENVS else "def",
                "sec": b["sec"],
                "stmt_start": b["start"],
                "stmt_end": b["end"],
                "proof_spans": [],
                "stmt_text": b["text"],
                "proof_text": "",
                "all_labels": list(lbls),
            }
            for l in lbls:
                l2o[l] = nid

    for i, b in enumerate(blocks):
        if b["env"] == "proof":
            m_opt = re.search(r"\\begin\{proof\}\[([^\]]+)\]", b["text"])
            targets = []
            if m_opt:
                for r in re.findall(r"\\(?:ref|eqref)\{([^}]+)\}", m_opt.group(1)):
                    if r in l2o and l2o[r] not in targets:
                        targets.append(l2o[r])
            if not targets:
                for j in range(i - 1, -1, -1):
                    if blocks[j]["env"] != "proof":
                        lbls = re.findall(r"\\label\{([^}]+)\}", blocks[j]["text"])
                        main_lbl = lbls[0] if lbls else f"UNLABELED_{blocks[j]['env']}_L{blocks[j]['start']}"
                        targets = [f"{prefix}:{main_lbl}"]
                        break
            for t in targets:
                nodes[t]["proof_spans"].append((b["start"], b["end"]))
                nodes[t]["proof_text"] += "\n" + b["text"]
                for l in re.findall(r"\\label\{([^}]+)\}", b["text"]):
                    l2o[l] = t

    # Explicit prose proof in Beal_main.tex for thm:orders (L2738-L3011 ending with \hfill\(\square\))
    if prefix == "Beal":
        nodes["Beal:thm:orders"]["proof_spans"].append((2738, 3011))
        nodes["Beal:thm:orders"]["proof_text"] += "\n" + "".join(lines[2737:3011])
        for ln in range(2738, 3012):
            in_block.add(ln)

    for nid, n in nodes.items():
        n["tex_stats"] = normalize_tex(n["stmt_text"] + "\n" + n["proof_text"])
        n["fin_lim_stmt"] = "LIM" if LIM_REGEX.search(n["stmt_text"]) else "FIN"
        n["fin_lim_stmt_proof"] = (
            "LIM" if LIM_REGEX.search(n["stmt_text"] + "\n" + n["proof_text"]) else "FIN"
        )

    # Prose equation bridges (non-section labels in prose between formal environments)
    prose = {}
    plk = defaultdict(list)
    for idx, line in enumerate(lines, 1):
        if idx not in in_block:
            plk[line_sec[idx]].append((idx, line))
    for (sec, subsec), pl in plk.items():
        txt = "".join(l for _, l in pl)
        pid = f"{prefix}:PROSE:{sec}::{subsec}"
        prose[pid] = {
            "id": pid,
            "paper": prefix,
            "sec": sec,
            "subsec": subsec,
            "text": txt,
            "start": pl[0][0],
            "end": pl[-1][0],
        }
        for l in re.findall(r"\\label\{([^}]+)\}", txt):
            if l not in l2o and l not in sec_labels:
                l2o[l] = pid

    return nodes, prose, l2o, sec_labels, lines


def main():
    all_nodes, all_prose, l2o, seclbls, file_lines = {}, {}, {}, {}, {}
    for fn, pref in PAPERS:
        ns, ps, m, sl, ls = parse_paper(fn, pref)
        all_nodes.update(ns)
        all_prose.update(ps)
        l2o[pref] = m
        seclbls[pref] = sl
        file_lines[pref] = ls

    all_ent = {**all_nodes, **all_prose}

    # Extract raw edges (including multiedge call counts) and external citations
    raw_edges = []  # (u, v, edge_type, raw_ref)
    ext_cites = defaultdict(list)  # eid -> list of cite keys

    for eid, ent in all_ent.items():
        p = ent["paper"]
        txt = (ent["stmt_text"] + "\n" + ent["proof_text"]) if eid in all_nodes else ent["text"]
        for r in re.findall(r"\\(?:ref|eqref)\{([^}]+)\}", txt):
            if r in l2o[p] and l2o[p][r] != eid and r not in seclbls[p]:
                raw_edges.append((eid, l2o[p][r], "internal_ref", r))
        for macro, tp in [
            ("Hfull", "H31"),
            ("Hlab", "H31"),
            ("Wfull", "W33"),
            ("Wlab", "W33"),
            ("Pfull", "P00"),
            ("Plab", "P00"),
        ]:
            for r in re.findall(r"\\" + macro + r"\{([^}]+)\}", txt):
                if r in l2o[tp] and r not in seclbls[tp]:
                    raw_edges.append((eid, l2o[tp][r], f"cross_{tp}", r))
        for grp in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", txt):
            for k in grp.split(","):
                k = k.strip()
                if k:
                    ext_cites[eid].append(k)

    def contract_to_formal_graph(allowed_papers):
        """
        Compute reachable entities (formal nodes + prose bridges) from Beal:thm:beal,
        and contract prose bridges into direct formal-to-formal dependency edges
        while preserving unique edges and call-site multiedge counts.
        """
        adj_ent = defaultdict(list)
        for u, v, et, r in raw_edges:
            if all_ent[u]["paper"] in allowed_papers and all_ent[v]["paper"] in allowed_papers:
                adj_ent[u].append((v, et, r))

        # BFS over entities
        vis = set()
        q = ["Beal:thm:beal"]
        while q:
            c = q.pop(0)
            if c in vis:
                continue
            vis.add(c)
            for nxt, _, _ in adj_ent[c]:
                if nxt not in vis:
                    q.append(nxt)

        vis_formal = sorted(x for x in vis if x in all_nodes)
        vis_formal_set = set(vis_formal)

        # Contract prose bridges: for each formal u in vis_formal, follow edges through prose bridges
        # to formal v in vis_formal (stopping at first formal node reached).
        formal_multiedges = Counter()  # (u, v, edge_type) -> count
        for u in vis_formal:
            for v, et, r in adj_ent[u]:
                if v in vis_formal_set:
                    formal_multiedges[(u, v, et)] += 1
                elif v in all_prose:
                    # BFS through prose bridges only
                    p_vis = {v}
                    pq = [v]
                    while pq:
                        cur = pq.pop(0)
                        for nxt, et2, _ in adj_ent[cur]:
                            if nxt in vis_formal_set and nxt != u:
                                bridge_et = et2 if et2.startswith("cross_") else "prose_bridge_ref"
                                formal_multiedges[(u, nxt, bridge_et)] += 1
                            elif nxt in all_prose and nxt not in p_vis:
                                p_vis.add(nxt)
                                pq.append(nxt)

        unique_edges = sorted({(u, v) for (u, v, _) in formal_multiedges})
        # External citations from all reachable entities (formal + reachable prose bridges)
        cite_counts = Counter()
        for e in vis:
            for k in ext_cites[e]:
                cite_counts[k] += 1

        return vis, vis_formal, unique_edges, formal_multiedges, cite_counts

    # =========================================================================
    # 1. BASELINE S0 ACROSS ALL THREE SCOPES
    # =========================================================================
    scopes = [
        ("L1_Beal", {"Beal"}),
        ("L2_Beal_H31", {"Beal", "H31"}),
        ("G_4paper", {"Beal", "H31", "W33", "P00"}),
    ]

    s0_results = {}
    print("=" * 78)
    print("PUB-G01 STRUCTURAL AUDIT: BASELINE S0 (ROOT = Beal:thm:beal)")
    print("=" * 78)
    for sname, allowed in scopes:
        vis, vf, uedges, medges, cites = contract_to_formal_graph(allowed)
        stmts = [x for x in vf if all_nodes[x]["kind"] == "stmt"]
        defs = [x for x in vf if all_nodes[x]["kind"] == "def"]
        stmt_edges = [(u, v) for (u, v) in uedges if all_nodes[u]["kind"] == "stmt" and all_nodes[v]["kind"] == "stmt"]
        stmt_calls = sum(
            cnt for (u, v, _), cnt in medges.items()
            if all_nodes[u]["kind"] == "stmt" and all_nodes[v]["kind"] == "stmt"
        )
        total_norm_lines = sum(all_nodes[x]["tex_stats"]["norm_lines"] for x in stmts)
        total_norm_tokens = sum(all_nodes[x]["tex_stats"]["norm_tokens"] for x in stmts)
        s0_results[sname] = {
            "allowed": allowed,
            "vis_all": vis,
            "formal_all": vf,
            "stmts": stmts,
            "defs": defs,
            "unique_edges_all": uedges,
            "unique_edges_stmt": stmt_edges,
            "multiedges_all": medges,
            "call_count_stmt": stmt_calls,
            "norm_lines_stmt": total_norm_lines,
            "norm_tokens_stmt": total_norm_tokens,
            "cites": cites,
        }
        print(f"\n[{sname}]")
        print(f"  Reachable statement nodes N0_stmt = {len(stmts)} (defs N0_def = {len(defs)}, total = {len(vf)})")
        print(f"  Unique edges (stmt->stmt) E0_stmt = {len(stmt_edges)} (all formal E0_all = {len(uedges)})")
        print(f"  Call-site multiedges (stmt->stmt) = {stmt_calls} (repeated calls = {stmt_calls - len(stmt_edges)})")
        print(f"  Normalized TeX (stmts): {total_norm_lines} non-empty lines, {total_norm_tokens} tokens")
        by_p = Counter(all_nodes[x]["paper"] for x in stmts)
        print(f"  By paper (stmts): {dict(by_p)}")
        print(f"  Top external cites in reachable subgraph: {cites.most_common(8)}")

    # =========================================================================
    # 2. DEFINE EXACT REPLACEMENTS & CANDIDATES (FIXED PRIOR TO DIFFING)
    # =========================================================================
    # Measure normalized TeX / proof size of our replacement texts from local reports
    # (for apples-to-apples comparison, note reports are Markdown/LaTeX hybrid, explicitly flagged!)
    def approx_md_tokens(text_str):
        return normalize_tex(text_str)

    # Exact replacement specifications
    # Tier 1: S1_strict (VERIFIED / unconditionally accepted for Beal profiles a_D, a_X)
    strict_replacements = [
        {
            "id": "R1_HA_R02_R03",
            "cycle": "HA-C01 / HA-G01 (v0.2)",
            "status": "VERIFIED",
            "scopes": ["L1_Beal", "L2_Beal_H31", "G_4paper"],
            "removed_nodes": ["Beal:lem:bounded", "Beal:lem:large"],
            "modified_nodes": [],
            "added_nodes": ["REP:HA-R02_exact_search_2p63", "REP:HA-R03_eisenstein_search_2p60"],
            "added_norm_lines_est": 95,
            "note": "Replaces M<2^57 rational search & p>=7 Eisenstein lemma with C++ certificates M<2^63 (Z) and M<2^60 (E).",
        },
        {
            "id": "R2_HA_T01_T02_T03",
            "cycle": "HA-C01 / HA-G01 (v0.2)",
            "status": "VERIFIED",
            "scopes": ["L1_Beal", "L2_Beal_H31", "G_4paper"],
            "removed_nodes": ["Beal:lem:Fpair", "Beal:lem:arch"],
            "modified_nodes": ["Beal:lem:F4inc", "Beal:lem:F4off", "Beal:lem:Dtwo", "Beal:lem:Xtwo", "Beal:lem:Dthree", "Beal:lem:Xthree", "Beal:lem:combine"],
            "added_nodes": ["REP:HA-T01_upper_second_ell_le_1", "REP:HA-T02_local_budgets_DX", "REP:HA-T03_jensen_cubic_arch"],
            "added_norm_lines_est": 180,
            "note": "Replaces full Eq.(4.11) <p>-divisibility & fine archimedean optimization; drops 3-freq Eq.(4.15) at D/p=2 (lem:F4cube stays for p=3).",
        },
        {
            "id": "R3_FOUND_G01_W33_direct",
            "cycle": "FOUND-G01 / FOUND-C01",
            "status": "VERIFIED",
            "scopes": ["L1_Beal", "L2_Beal_H31", "G_4paper"],
            "removed_nodes": [],  # In L1 removes 5 direct Windows cites; in G_4paper W33 nodes remain reachable via H31 (140 cites)!
            "modified_nodes": ["Beal:lem:Fcoefficient"],
            "added_nodes": ["REP:G01-ThmB1_Ainf_lift", "REP:G01-ThmB2_partial_rules"],
            "added_norm_lines_est": 110,
            "removes_direct_cites_Beal": {"Windows": 5},
            "note": "Eliminates all 5 direct citations to [33]/Windows in Beal_main.tex via classical Fontaine+Witt; does NOT eliminate 140 transitive Windows citations inside H31.",
        },
        {
            "id": "R4_FOUND_G01_H31_local",
            "cycle": "FOUND-G01 / FOUND-C01",
            "status": "VERIFIED",
            "scopes": ["L1_Beal", "L2_Beal_H31", "G_4paper"],
            # H31:lem:E1layers is called ONLY by Beal (so removed in L2/G_4paper); H31:lem:E1pivots is still called by H31:lem:W-column!
            "removed_nodes_by_scope": {
                "L1_Beal": [],
                "L2_Beal_H31": ["H31:lem:E1layers"],
                "G_4paper": ["H31:lem:E1layers"],
            },
            "modified_nodes": [],
            "added_nodes": ["REP:G01-ThmB3_isolated_pivots_I1_I2", "REP:C01-T01_rank2_E1pivots"],
            "added_norm_lines_est": 95,
            "note": "Eliminates direct Beal imports of H31:lem:E1layers & H31:lem:E1pivots; H31:lem:E1pivots remains reachable in L2/G via H31:lem:W-column.",
        },
        {
            "id": "R5_FOUND_G02_T01",
            "cycle": "FOUND-G02",
            "status": "VERIFIED",
            "scopes": ["L2_Beal_H31", "G_4paper"],
            "removed_nodes": [],  # Removes only the unstable-branch call edge thm:W-stability -> thm:E; thm:E stays via stable branch
            "modified_nodes": ["H31:thm:W-stability"],
            "added_nodes": ["REP:G02-T01_WQ_positivity_IV"],
            "added_norm_lines_est": 45,
            "note": "Proves W_Q(a_D)>0, W_Q(a_X)>0 by exact Fraction intervals, severing unstable branch -> thm:E; thm:E remains via stable branch.",
        },
        {
            "id": "R6_FOUND_G02_T02",
            "cycle": "FOUND-G02",
            "status": "VERIFIED",
            "scopes": ["L2_Beal_H31", "G_4paper"],
            "removed_nodes": ["H31:cor:E3trace"],
            "modified_nodes": ["H31:thm:E"],
            "added_nodes": ["REP:G02-T02_finite_trace_tUX"],
            "added_norm_lines_est": 60,
            "note": "Replaces asymptotic cor:E3trace (X->inf) with explicit finite step profiles t_{U,X}; lem:E1 & lem:E3components remain via cor:E3extend.",
        },
        {
            "id": "R7_FOUND_G02_T03",
            "cycle": "FOUND-G02",
            "status": "VERIFIED",
            "scopes": ["L2_Beal_H31", "G_4paper"],
            "removed_nodes": ["H31:lem:E-merged"],
            "modified_nodes": ["H31:lem:E-clipping"],
            "added_nodes": ["REP:G02-T03_const_PU_eta1_check"],
            "added_norm_lines_est": 20,
            "note": "On constant mark P_U with eta=+1 (all 3 Beal branches), lem:E-merged is unneeded and (r_s-r_z)^2=0 in lem:E-clipping.",
        },
    ]

    # Tier 2: S1_cond (CONDITIONAL / limit-regime X->inf, pending PUB-G02 audit)
    cond_replacements = [
        {
            "id": "C1_C05_G06_frame_linear",
            "cycle": "C05 + G06",
            "status": "CONDITIONAL",
            "scopes": ["L2_Beal_H31", "G_4paper"],
            "removed_nodes": [],  # Strengthens bounds inside existing nodes; removes 0 theorem nodes!
            "modified_nodes": ["H31:prop:E2transfer", "H31:lem:E-lines", "H31:prop:E-presentation"],
            "added_nodes": [
                "REP:C05-T01_weighted_frame",
                "REP:C05-T02_schur_reduction",
                "REP:C05-T03_pure_null_disp0",
                "REP:C05-T04_dedup_sink_steps",
                "REP:G06-T01_linear_J0_core_norm",
            ],
            "added_norm_lines_est": 240,
            "note": "Limit-regime (X->inf) quantitative refinement: removes 0 theorem nodes, modifies 3, adds 5 lemmas; cuts sufficient N_min by 4.74e8x (X/Z) and 8.21e10x (D). Pending PUB-G02.",
        },
    ]

    # Tier 3: S1_cand (OPEN / CANDIDATE: Loop 4b m0=1 + t-aligned shredder, unverified)
    cand_replacements = [
        {
            "id": "C2_Loop4b_candidate",
            "cycle": "SESSION_SYNTHESIS (Test 1)",
            "status": "OPEN",
            "scopes": ["L2_Beal_H31", "G_4paper"],
            "removed_nodes": ["H31:cor:E-localize"],
            "modified_nodes": ["H31:prop:E-presentation"],
            "added_nodes": ["REP:Loop4b-m0_eq_1_check", "REP:Loop4b-t_aligned_shredder"],
            "added_norm_lines_est": 70,
            "note": "Unverified candidate conditional on m0=1 (1 connected component) + t-aligned Stage-2 shredder. Pending PUB-G02.",
        },
    ]

    def evaluate_tier(sname, reps):
        base = s0_results[sname]
        stmts0 = set(base["stmts"])
        n0 = len(stmts0)
        removed = set()
        modified = set()
        added = []
        added_lines = 0

        for r in reps:
            if sname not in r["scopes"]:
                continue
            rem_list = r.get("removed_nodes_by_scope", {}).get(sname, r.get("removed_nodes", []))
            for x in rem_list:
                if x in stmts0:
                    removed.add(x)
            for x in r.get("modified_nodes", []):
                if x in stmts0 and x not in removed:
                    modified.add(x)
            for a in r.get("added_nodes", []):
                if a not in added:
                    added.append(a)
            added_lines += r.get("added_norm_lines_est", 0)

        n1 = n0 - len(removed) + len(added)
        delta_n = n0 - n1
        r_n = delta_n / n0 if n0 else 0.0
        cov_nodes = len(removed | modified)
        cov_ratio = cov_nodes / n0 if n0 else 0.0
        del_only_ratio = len(removed) / n0 if n0 else 0.0

        # Normalized TeX lines of removed vs modified original nodes
        rem_lines = sum(all_nodes[x]["tex_stats"]["norm_lines"] for x in removed)
        mod_lines = sum(all_nodes[x]["tex_stats"]["norm_lines"] for x in modified)
        tot_lines0 = base["norm_lines_stmt"]
        line_cov_ratio = (rem_lines + mod_lines) / tot_lines0 if tot_lines0 else 0.0
        line_net_delta = rem_lines - added_lines  # conservative net line change on replaced items only

        # Edge count change on stmt->stmt graph (exact for removed nodes; replacement nodes reconnect to same boundary)
        e0 = len(base["unique_edges_stmt"])
        edges_touching_removed = [
            (u, v) for (u, v) in base["unique_edges_stmt"] if u in removed or v in removed
        ]
        # Note: each added replacement node has at least 1 incoming & 1 outgoing edge in the proof chain
        return {
            "N0": n0,
            "removed_count": len(removed),
            "removed_nodes": sorted(removed),
            "modified_count": len(modified),
            "modified_nodes": sorted(modified),
            "added_count": len(added),
            "added_nodes": added,
            "N1": n1,
            "Delta_N": delta_n,
            "r_N_pct": round(100.0 * r_n, 2),
            "deletion_only_pct": round(100.0 * del_only_ratio, 2),
            "coverage_nodes": cov_nodes,
            "coverage_pct": round(100.0 * cov_ratio, 2),
            "E0_stmt": e0,
            "edges_on_removed": len(edges_touching_removed),
            "norm_lines_S0": tot_lines0,
            "norm_lines_removed": rem_lines,
            "norm_lines_modified": mod_lines,
            "norm_lines_added_est": added_lines,
            "norm_lines_coverage_pct": round(100.0 * line_cov_ratio, 2),
        }

    diff_summary = {}
    print("\n" + "=" * 78)
    print("PUB-G01 BEFORE / AFTER COMPARISON (COMPRESSION vs COVERAGE)")
    print("=" * 78)
    for sname, _ in scopes:
        diff_summary[sname] = {
            "S1_strict": evaluate_tier(sname, strict_replacements),
            "S1_cond": evaluate_tier(sname, strict_replacements + cond_replacements),
            "S1_cand": evaluate_tier(sname, strict_replacements + cond_replacements + cand_replacements),
        }
        print(f"\n--- Scope: {sname} (N0_stmt = {s0_results[sname]['stmts'].__len__()}) ---")
        for tname in ["S1_strict", "S1_cond", "S1_cand"]:
            d = diff_summary[sname][tname]
            print(
                f"  {tname:10s}: N0={d['N0']:3d} -> N1={d['N1']:3d} | "
                f"rem={d['removed_count']:2d}, mod={d['modified_count']:2d}, add={d['added_count']:2d} | "
                f"Delta_N={d['Delta_N']:+3d} (r_N={d['r_N_pct']:+6.2f}%) | "
                f"del_only={d['deletion_only_pct']:5.2f}% | "
                f"COVERAGE={d['coverage_nodes']:2d}/{d['N0']} ({d['coverage_pct']:5.2f}%) | "
                f"TeX_line_cov={d['norm_lines_coverage_pct']:5.2f}%"
            )

    # =========================================================================
    # 3. FIN / LIM AUDIT ON 31_Absolute_spectral_height.tex (H31)
    # =========================================================================
    print("\n" + "=" * 78)
    print("PUB-G01 FIN / LIM AUDIT ON 31_Absolute_spectral_height.tex")
    print("=" * 78)
    h31_stmts_all = [n for n in all_nodes.values() if n["paper"] == "H31" and n["kind"] == "stmt"]
    h31_reach_set = set(x for x in s0_results["L2_Beal_H31"]["stmts"] if all_nodes[x]["paper"] == "H31")

    # Build H31-internal dependency adjacency (contracted) for transitive FIN check
    h31_adj = defaultdict(set)
    for u, v in s0_results["L2_Beal_H31"]["unique_edges_stmt"]:
        if all_nodes[u]["paper"] == "H31" and all_nodes[v]["paper"] == "H31":
            h31_adj[u].add(v)

    def has_lim_ancestor(nid):
        vis = set()
        q = [nid]
        while q:
            c = q.pop(0)
            if c in vis:
                continue
            vis.add(c)
            if all_nodes[c]["fin_lim_stmt_proof"] == "LIM":
                return True
            for nxt in h31_adj[c]:
                if nxt not in vis:
                    q.append(nxt)
        return False

    sec_order = []
    for n in h31_stmts_all:
        if n["sec"] not in sec_order:
            sec_order.append(n["sec"])

    fin_lim_table = []
    for sec in sec_order:
        ss = [n for n in h31_stmts_all if n["sec"] == sec]
        rs = [n for n in ss if n["id"] in h31_reach_set]
        row = {
            "section": sec,
            "all_count": len(ss),
            "all_stmt_only_FIN": sum(1 for n in ss if n["fin_lim_stmt"] == "FIN"),
            "all_stmt_only_LIM": sum(1 for n in ss if n["fin_lim_stmt"] == "LIM"),
            "all_stmt_proof_FIN": sum(1 for n in ss if n["fin_lim_stmt_proof"] == "FIN"),
            "all_stmt_proof_LIM": sum(1 for n in ss if n["fin_lim_stmt_proof"] == "LIM"),
            "reach_count": len(rs),
            "reach_stmt_proof_FIN": sum(1 for n in rs if n["fin_lim_stmt_proof"] == "FIN"),
            "reach_stmt_proof_LIM": sum(1 for n in rs if n["fin_lim_stmt_proof"] == "LIM"),
            "reach_transitive_FIN": sum(1 for n in rs if not has_lim_ancestor(n["id"])),
            "reach_transitive_LIM": sum(1 for n in rs if has_lim_ancestor(n["id"])),
        }
        fin_lim_table.append(row)
        print(
            f"  {sec:48s} | ALL={row['all_count']:2d} (stmtFIN={row['all_stmt_only_FIN']:2d}/{row['all_stmt_only_LIM']:2d}, "
            f"fullFIN={row['all_stmt_proof_FIN']:2d}/{row['all_stmt_proof_LIM']:2d}) | "
            f"REACH={row['reach_count']:2d} (fullFIN={row['reach_stmt_proof_FIN']:2d}/{row['reach_stmt_proof_LIM']:2d}, "
            f"transFIN={row['reach_transitive_FIN']:2d}/{row['reach_transitive_LIM']:2d})"
        )

    tot_all = sum(r["all_count"] for r in fin_lim_table)
    tot_all_sfin = sum(r["all_stmt_only_FIN"] for r in fin_lim_table)
    tot_all_slim = sum(r["all_stmt_only_LIM"] for r in fin_lim_table)
    tot_all_ffin = sum(r["all_stmt_proof_FIN"] for r in fin_lim_table)
    tot_all_flim = sum(r["all_stmt_proof_LIM"] for r in fin_lim_table)
    tot_r = sum(r["reach_count"] for r in fin_lim_table)
    tot_r_ffin = sum(r["reach_stmt_proof_FIN"] for r in fin_lim_table)
    tot_r_flim = sum(r["reach_stmt_proof_LIM"] for r in fin_lim_table)
    tot_r_tfin = sum(r["reach_transitive_FIN"] for r in fin_lim_table)
    tot_r_tlim = sum(r["reach_transitive_LIM"] for r in fin_lim_table)
    print(
        f"  {'TOTAL H31':48s} | ALL={tot_all:2d} (stmtFIN={tot_all_sfin:2d}/{tot_all_slim:2d}, "
        f"fullFIN={tot_all_ffin:2d}/{tot_all_flim:2d}) | "
        f"REACH={tot_r:2d} (fullFIN={tot_r_ffin:2d}/{tot_r_flim:2d}, "
        f"transFIN={tot_r_tfin:2d}/{tot_r_tlim:2d})"
    )

    # Check the "68.8% lines" figure: sections A+B+C+D vs total 17,332 lines of H31
    h31_lines_total = len(file_lines["H31"])
    # Check section line spans in H31
    h31_sec_lines = []
    sec_starts = [
        (i, re.match(r"\s*\\section\*?\{([^}]*)\}", l).group(1))
        for i, l in enumerate(file_lines["H31"], 1)
        if re.match(r"\s*\\section\*?\{([^}]*)\}", l)
    ]
    print("\n=== H31 Section Line Spans (total lines =", h31_lines_total, ") ===")
    for idx, (s_ln, title) in enumerate(sec_starts):
        e_ln = sec_starts[idx + 1][0] - 1 if idx + 1 < len(sec_starts) else h31_lines_total
        cnt = e_ln - s_ln + 1
        h31_sec_lines.append({"section": title, "start": s_ln, "end": e_ln, "lines": cnt, "pct": round(100.0 * cnt / h31_lines_total, 2)})
        print(f"  L{s_ln:5d}-L{e_ln:5d} ({cnt:5d} lines, {100.0*cnt/h31_lines_total:5.2f}%): {title}")

    # =========================================================================
    # 4. IMPORT REGISTRY (DIRECT vs TRANSITIVE, BEFORE vs AFTER)
    # =========================================================================
    # Count exact cites in Beal_main (reachable) vs H31 (reachable) vs W33 (reachable) vs P00 (reachable)
    import_registry = {}
    for sname, _ in scopes:
        c = s0_results[sname]["cites"]
        bundled_keys = {"Height", "Windows", "Prices"}
        unbundled_comp = {k: v for k, v in c.items() if k in UNBUNDLED_COMPANION_KEYS}
        classical = {k: v for k, v in c.items() if k not in bundled_keys and k not in UNBUNDLED_COMPANION_KEYS}
        import_registry[sname] = {
            "Height_31_cites": c.get("Height", 0),
            "Windows_33_cites": c.get("Windows", 0),
            "Prices_P00_cites": c.get("Prices", 0),
            "unbundled_companion_cites": unbundled_comp,
            "classical_unique_keys": len(classical),
            "classical_total_cites": sum(classical.values()),
            "top_classical": sorted(classical.items(), key=lambda kv: -kv[1])[:12],
        }

    # Verify direct vs transitive Windows ([33]) citations in S0 vs S1_strict
    beal_win_s0 = import_registry["L1_Beal"]["Windows_33_cites"]
    l2_win_s0 = import_registry["L2_Beal_H31"]["Windows_33_cites"]
    h31_only_win = l2_win_s0 - beal_win_s0
    print("\n" + "=" * 78)
    print("PUB-G01 EXTERNAL IMPORT REGISTRY (DIRECT vs TRANSITIVE)")
    print("=" * 78)
    print(f"  Windows ([33]) cites in reachable Beal_main.tex (direct):     S0={beal_win_s0} -> S1_strict=0 (REPLACED by G01-ThmB1/B2)")
    print(f"  Windows ([33]) cites in reachable H31 (transitive):           S0={h31_only_win} -> S1_strict={h31_only_win} (UNCHANGED)")
    print(f"  Prices (P00) cites in reachable H31 (transitive):             S0={import_registry['L2_Beal_H31']['Prices_P00_cites']} -> S1_strict={import_registry['L2_Beal_H31']['Prices_P00_cites']} (UNCHANGED)")
    print(f"  Unbundled OpenAI companion cites in G_4paper:                 {import_registry['G_4paper']['unbundled_companion_cites']}")
    print(f"  Classical bibliography keys in G_4paper (reachable):          {import_registry['G_4paper']['classical_unique_keys']} unique keys, {import_registry['G_4paper']['classical_total_cites']} total cites")

    # =========================================================================
    # 5. WRITE ALL STRUCTURED OUTPUT ARTIFACTS
    # =========================================================================
    # 5a. graph_S0_nodes.jsonl (all reachable formal nodes in G_4paper)
    g4_formal = s0_results["G_4paper"]["formal_all"]
    l1_set = set(s0_results["L1_Beal"]["formal_all"])
    l2_set = set(s0_results["L2_Beal_H31"]["formal_all"])
    with open(os.path.join(OUT_DIR, "graph_S0_nodes.jsonl"), "w", encoding="utf-8") as f:
        for nid in g4_formal:
            n = all_nodes[nid]
            rec = {
                "id": nid,
                "paper": n["paper"],
                "file": n["file"],
                "label": n["label"],
                "env": n["env"],
                "kind": n["kind"],
                "section": n["sec"],
                "stmt_lines": [n["stmt_start"], n["stmt_end"]],
                "proof_spans": n["proof_spans"],
                "tex_stats": n["tex_stats"],
                "fin_lim_stmt": n["fin_lim_stmt"],
                "fin_lim_stmt_proof": n["fin_lim_stmt_proof"],
                "in_L1": nid in l1_set,
                "in_L2": nid in l2_set,
                "in_G_4paper": True,
            }
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")

    # 5b. graph_S0_edges.jsonl (all contracted formal edges in G_4paper with call multiplicities)
    with open(os.path.join(OUT_DIR, "graph_S0_edges.jsonl"), "w", encoding="utf-8") as f:
        for (u, v, et), cnt in sorted(s0_results["G_4paper"]["multiedges_all"].items()):
            rec = {
                "source": u,
                "target": v,
                "edge_type": et,
                "call_count": cnt,
                "in_L1": (u in l1_set and v in l1_set),
                "in_L2": (u in l2_set and v in l2_set),
            }
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")

    # 5c. graph_diff_S0_to_S1.json
    with open(os.path.join(OUT_DIR, "graph_diff_S0_to_S1.json"), "w", encoding="utf-8") as f:
        json.dump(
            {
                "root": "Beal:thm:beal",
                "scopes": diff_summary,
                "fin_lim_H31": fin_lim_table,
                "h31_section_lines": h31_sec_lines,
                "strict_replacements": strict_replacements,
                "cond_replacements": cond_replacements,
                "cand_replacements": cand_replacements,
            },
            f,
            ensure_ascii=False,
            indent=2,
        )

    # 5d. import_registry.json
    with open(os.path.join(OUT_DIR, "import_registry.json"), "w", encoding="utf-8") as f:
        json.dump(import_registry, f, ensure_ascii=False, indent=2)

    # 5e. claims.jsonl
    d_l1 = diff_summary["L1_Beal"]["S1_strict"]
    d_l2 = diff_summary["L2_Beal_H31"]["S1_strict"]
    d_l2c = diff_summary["L2_Beal_H31"]["S1_cond"]
    d_g4 = diff_summary["G_4paper"]["S1_strict"]
    d_g4c = diff_summary["G_4paper"]["S1_cond"]

    claims = [
        {
            "claim_id": "PUB-G01-C01",
            "status": "VERIFIED",
            "statement": "Thesis '10-15% of the proof was reduced by applying the methodology' is REFUTED as a net graph-compression claim across all three scopes (L1, L2, G_4paper) when replacement nodes are counted.",
            "metrics": {
                "L1_strict_r_N_pct": d_l1["r_N_pct"],
                "L2_strict_r_N_pct": d_l2["r_N_pct"],
                "G4_strict_r_N_pct": d_g4["r_N_pct"],
                "L2_cond_r_N_pct": d_l2c["r_N_pct"],
                "G4_cond_r_N_pct": d_g4c["r_N_pct"],
            },
            "source": "BEAL_FOUND_SOURCE_PACK_v0.1.zip (4 TeX files, 48,975 lines)",
        },
        {
            "claim_id": "PUB-G01-C02",
            "status": "VERIFIED",
            "statement": (
                f"Coverage (touched/reworked nodes) is strictly distinct from net compression (Delta_N = N0 - N1). "
                f"Under S1_strict, node coverage is {d_l1['coverage_pct']:.2f}% in L1 ({d_l1['coverage_nodes']}/{d_l1['N0']}), "
                f"{d_l2['coverage_pct']:.2f}% in L2 ({d_l2['coverage_nodes']}/{d_l2['N0']}), and "
                f"{d_g4['coverage_pct']:.2f}% in G_4paper ({d_g4['coverage_nodes']}/{d_g4['N0']}); "
                f"under S1_cond (adding C05/G06), coverage is {d_l2c['coverage_pct']:.2f}% in L2 ({d_l2c['coverage_nodes']}/{d_l2c['N0']}) "
                f"and {d_g4c['coverage_pct']:.2f}% in G_4paper ({d_g4c['coverage_nodes']}/{d_g4c['N0']}), "
                f"while net node count increases (Delta_N < 0) because replacements add more lemmas than they delete."
            ),
            "metrics": {
                "L1_cov_pct": d_l1["coverage_pct"],
                "L2_strict_cov_pct": d_l2["coverage_pct"],
                "L2_cond_cov_pct": d_l2c["coverage_pct"],
                "G4_strict_cov_pct": d_g4["coverage_pct"],
                "G4_cond_cov_pct": d_g4c["coverage_pct"],
            },
            "source": "graph_diff_S0_to_S1.json",
        },
        {
            "claim_id": "PUB-G01-C03",
            "status": "VERIFIED",
            "statement": "Direct vs transitive imports: FOUND-G01 eliminates all 5 direct citations to [33]/Windows inside Beal_main.tex, but 0 of the 134 reachable transitive Windows citations and 0 of the 149 reachable transitive Prices citations inside 31_Absolute_spectral_height.tex are eliminated.",
            "metrics": {
                "Beal_direct_Windows_S0": beal_win_s0,
                "Beal_direct_Windows_S1": 0,
                "H31_transitive_Windows_S0": h31_only_win,
                "H31_transitive_Prices_S0": import_registry["L2_Beal_H31"]["Prices_P00_cites"],
            },
            "source": "import_registry.json",
        },
        {
            "claim_id": "PUB-G01-C04",
            "status": "VERIFIED",
            "statement": "FIN/LIM audit on 31_Absolute_spectral_height.tex resolves the 45/12 vs 46/11 (=57) discrepancy: the actual primary file contains 76 formal statements (63 reachable from Beal:thm:beal). Under statement+proof syntactic limit markers, ALL=38 FIN / 38 LIM and REACH=28 FIN / 35 LIM; under transitive FIN (no LIM ancestor in H31), REACH=9 FIN / 54 LIM (computed dynamically below). Syntactic FIN is NOT proof of full constructive unfolding.",
            "metrics": {
                "H31_all_stmts": tot_all,
                "H31_all_stmt_only_FIN_LIM": [tot_all_sfin, tot_all_slim],
                "H31_all_full_FIN_LIM": [tot_all_ffin, tot_all_flim],
                "H31_reach_stmts": tot_r,
                "H31_reach_full_FIN_LIM": [tot_r_ffin, tot_r_flim],
                "H31_reach_transitive_FIN_LIM": [tot_r_tfin, tot_r_tlim],
            },
            "source": "31_Absolute_spectral_height.tex",
        },
        {
            "claim_id": "PUB-G01-C05",
            "status": "CONDITIONAL",
            "statement": "C05 + G06 (and candidate Loop 4b) yield 9-11 orders of magnitude reduction in sufficient limit-regime parameter N_min (X/Z: 1.23e16 -> 2.59e7 [4.74e8x]; D: 2.05e19 -> 2.50e8 [8.21e10x]; Loop 4b candidate: 5.55e6 and 5.33e7), NOT a reduction in proof graph nodes (0 nodes deleted in C05/G06, +5 added), NOT runtime, and NOT OpenAI resource baselines. Pending independent PUB-G02 audit.",
            "source": "BEAL_MHT_FRAME_C05_REPORT.md, BEAL_MHT_FRAME_G06_REPORT.md, BEAL_MHT_SESSION_SYNTHESIS_2026-12-17.md",
        },
        {
            "claim_id": "PUB-G01-C06",
            "status": "OPEN",
            "statement": "Global denominator beyond the 4-paper bundled TeX corpus (unbundled companion preprints Adelic, Geometry, ERH, Dedekind, abc) is NO_GLOBAL_METRIC; formal proof-step length across the 4-paper corpus is NO_GLOBAL_STEP_METRIC (no shared formal proof calculus / traceable full derivation).",
            "source": "import_registry.json",
        },
        {
            "claim_id": "PUB-G01-C07",
            "status": "VERIFIED",
            "statement": "Methodology attribution & non-causal boundary: all graph/hook reconstructions in BEAL were executed by human author + LLMs (ChatGPT/Gemini) with bespoke verification scripts, NOT by an automated dialectical parser implementation (mathparser); this is a post-hoc case reconstruction, not a blind experiment and provides no causal efficacy estimate against a baseline.",
            "source": "BEAL_PUBLICATION_DECISION_2026-12-17.md",
        },
    ]
    # Update C04 transitive FIN text accurately
    claims[3]["statement"] = (
        f"FIN/LIM audit on 31_Absolute_spectral_height.tex resolves the 45/12 vs 46/11 (=57) discrepancy: "
        f"the primary file contains {tot_all} formal statements ({tot_r} reachable from Beal:thm:beal). "
        f"Syntactic stmt-only: {tot_all_sfin} FIN / {tot_all_slim} LIM (all); "
        f"syntactic stmt+proof: {tot_all_ffin} FIN / {tot_all_flim} LIM (all) and {tot_r_ffin} FIN / {tot_r_flim} LIM (reachable); "
        f"transitive FIN (no LIM ancestor in H31): {tot_r_tfin} FIN / {tot_r_tlim} LIM (reachable). "
        f"Syntactic FIN is NOT proof of full constructive unfolding."
    )
    claims[2]["statement"] = (
        f"Direct vs transitive imports: FOUND-G01 eliminates all {beal_win_s0} direct citations to [33]/Windows inside "
        f"reachable Beal_main.tex, but 0 of the {h31_only_win} reachable transitive Windows citations and 0 of the "
        f"{import_registry['L2_Beal_H31']['Prices_P00_cites']} reachable transitive Prices citations inside "
        f"31_Absolute_spectral_height.tex are eliminated."
    )

    with open(os.path.join(OUT_DIR, "claims.jsonl"), "w", encoding="utf-8") as f:
        for c in claims:
            f.write(json.dumps(c, ensure_ascii=False) + "\n")

    print("\nALL PUB-G01 AUDIT CHECKS COMPLETED (EXIT 0).")


if __name__ == "__main__":
    main()
