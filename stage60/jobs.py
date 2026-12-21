"""Ordered commands, run from the indicated subdirectory with no old outputs."""

from pathlib import Path

JOBS = {}


def add(key, folder, *rows):
    tasks = []
    for row in rows:
        name, *args = row.split()
        tasks.append((folder, name + ".py", *args))
    JOBS.setdefault(str(key), []).extend(tasks)


add(
    37,
    "stage37/n4_dr",
    "cliff10",
    "q1_fierz",
    "lift_check",
    "ob_xi",
    "ob_eta",
    "s1_qs",
    "su2_density",
    "d1_weight52",
    "d1_scalar",
    "twist2_cov 2",
    "twist2_cov 4 3,4",
    "twist2",
)
add(
    "36dr",
    "stage36/ch3_2_3_5",
    "run_ff",
    "run_ff4",
    "run_cdd",
    "run_cdd4",
    "run_cvd",
    "run_cf",
    "run_ct",
    "run_nonbps",
    "chk_fierz",
    "master_integrals",
    "nphi_sign",
    "ana_glue",
    "ana_tables",
    "ana_g2split",
    "ana_glue4",
    "ana_open",
    "ana_open3",
    "ana_open3_fam",
    "ana_cdd",
    "ana_cf",
    "ana_ct",
    "ana_nonbps",
)
add(
    "31op",
    "stage31/oneloop",
    "check_conventions",
    "check_quartic_cme",
    "step0_bubbles pure",
    "step0_bubbles matter",
    "step0_triangles pure",
)
for theory, words in [
    ("gauge", "g.be g.be1 g1.be"),
    ("pure", "b.b c.b c.c"),
    ("matter", "b.b b.g b.be c.b c.c c.g c.be g.g g.be be.be"),
]:
    for pair in words.split():
        args = (
            " ".join(
                s[:-1] + " 1" if s.endswith("1") else s + " -" for s in pair.split(".")
            )
            + " "
            + theory
        )
        add(
            "31op",
            "stage31/oneloop",
            "step13_operator " + args,
            "step13_s0ct "
            + args
            + (" --cut" if theory == "matter" and pair == "c.b" else ""),
        )
add(
    "31op",
    "stage31/oneloop",
    "analysis_ops",
    "step4_examples",
    "step5_cohomology",
    "step5_threeletter",
)
add("33ring", "stage33/checks/oneloop_product", "conventions")
for pair, cfg in [("g be", "A B C D3 E3 F3"), ("be g", "A B"), ("g g", "A B C D3")]:
    add(
        "33ring",
        "stage33/checks/oneloop_product",
        *["kernels " + pair + " " + c for c in cfg.split()],
    )
add("33ring", "stage33/checks/oneloop_product", "analysis")
add(28, "stage28", "colour_check")
add(29, "stage29", "toy_check")
add(27, "stage27", "konishi_norm --engine")
add(
    "26two",
    "stage26/twoloop",
    "ct_lowering",
    "test_products",
    "test_oneloop",
    "test_oneloop_delta",
    "test_proj",
    "run_fff 0 1",
    "analyze_fff 0",
    "run_fff 1 1",
    "analyze_fff 1",
)
two = "stage31/twoloop"
add(
    "31hol",
    two,
    "cme_quartic",
    "test_fan b,b,b GS",
    "scan 0,1,2,3,4,5,6 b,b,b;c,b,b;g,b,be;g,g,b;c,g,be G0,GS",
    "scan 0,1,2,3,4,5,6 b,b,be;b,be,be;be,be,be;g,be,be G0,GS --tag=ybar",
    "analyze_scan",
    "scan_generic 0 b,b,b;g,b,be G0",
    "scan_generic 1,2,3 b,b,b;g,b,be GS,G0",
    "degree_summary",
    "np_check b,b,b;b,b,be L0",
    "np_analyze",
    "deriv_check",
)
add(
    "31sym",
    two,
    "symnum 0 b,b,b G0 L0,L1",
    "symnum 1 b,b,b;c,b,b;g,b,be G0 L0,L3,L4",
    "symnum 1 b,b,b GS L0,L3,L4",
    "symnum 1 be,be,be G0 L0,L4",
    "symnum 2 b,b,b;c,b,b;g,b,be G0 L2,L3,L4",
)
add(
    "31integral",
    two,
    "powercount_fan",
    "fan_ref_sd 40",
    "fan_measure 26,34",
    "integrate_diag 0 30,40",
    "assemble",
    "assemble_ybar",
    "assemble_ext",
)
add("31sign", "stage31/signaudit", "toy_sign", "engine_checks")
add(
    "31sign",
    "stage31/konishisign",
    "engine_letter",
    "engine_propagators",
    "konishi_ward",
    "superspace_chain",
)
add("31q2", "stage31/q2general", "region", "planar_check")
for sign in ("C111", "preC111", "C135"):
    add("31" + sign, "stage31/q2general", "symbolic")
    if sign != "C135":
        add(
            "31" + sign,
            "stage31/q2general",
            "check_n1",
            "q2_operator",
            "closure triples triples_big quads mass anomalous controls",
        )
add(32, "stage32/checks", "jacobian_ring")
add("33bm", "stage33/checks", "bm_normalization")
add("33bm", "stage33/brackets/checks", "binary_integrated")
add(39, "stage39/dr_fan", "forms", "cramer", "flat", "closed_form")
add(40, "stage40/evanescent", "matter_pole")
add(41, "stage41/covariant", "letters")
add(41, "stage41/kernel", "bv_kernel", "bv_kernel_cross", "bv_kernel_odd")

for sign in ("C111", "preC111", "C135"):
    add("31fit" + sign, "stage31/q2general", "check_n1")

# Retain the experimental inputs even when no prior output directory exists.
abelian = "stage34/abelian"
add(
    "34ab",
    abelian,
    *[
        "ab_kernels " + pair + " c1 G0,GS"
        for pair in "b b,b be,b c,b g,be b,be be,be c,be g,c b,c be,c c,c g,g b,g be,g c,g g".split(
            ","
        )
    ],
)
add(
    "34ab",
    abelian,
    *[
        "ab_kernels " + pair + " c2 G0,GS"
        for pair in "b b,b be,b c,b g,be b,be be,be c,be g,c b,c be,c c,c g,g b,g be,g c,g g".split(
            ","
        )
    ],
)
add(
    "34ab",
    abelian,
    *[
        "ab_kernels " + pair + " c3 G0,GS"
        for pair in "b b,b be,b c,b g,be b,be be,be c,be g,c b,c be,c c,c g,g b,g be,g c,g g".split(
            ","
        )
    ],
)
add(
    "34ab",
    abelian,
    *[
        "ab_kernels " + pair + " c4 G0,GS"
        for pair in "b b,b be,b c,b g,be b,be be,be c,be g,c b,c be,c c,c g,g b,g be,g c,g g".split(
            ","
        )
    ],
)
add(
    "34ab",
    abelian,
    *[
        "ab_kernels " + pair + " c5 G0,GS"
        for pair in "b b,b be,b c,b g,be b,be be,be g,c b,c be,c c,c g,g b,g be".split(
            ","
        )
    ],
)
add(
    "34ab",
    abelian,
    *[
        "ab_kernels " + pair + " c6 G0,GS"
        for pair in "b b,b be,b c,b g,be b,be be,be g,c b,g b,g be".split(",")
    ],
)
add(
    "34ab",
    abelian,
    *[
        "ab_kernels " + pair + " c8 G0,GS"
        for pair in "b b,b be,b c,b g,be b,be be,be g,c b,g b,g be".split(",")
    ],
)
add(
    "34ab",
    abelian,
    *["ab_kernels " + pair + " d1 G0" for pair in "be be,be g,g be,g g".split(",")],
)
add(
    "34ab",
    abelian,
    *["ab_kernels " + pair + " d2 G0" for pair in "be be,be g,g be,g g".split(",")],
)
add(
    "34ab",
    abelian,
    *[
        "ab_kernels " + pair + " d3 G0"
        for pair in "b b,b c,be c,c b,c be,c c,c g,g c".split(",")
    ],
)
add(
    "34ab",
    abelian,
    *["ab_kernels " + pair + " d4 G0" for pair in "b b,b c,c b,c c".split(",")],
)
add(
    "34ab",
    abelian,
    *["ab_kernels " + pair + " d5 G0" for pair in "b be,b g".split(",")],
)
add(
    "34ab",
    abelian,
    *["ab_kernels " + pair + " d6 G0" for pair in "be b,g b".split(",")],
)
add(
    "34ab",
    abelian,
    *["ab_kernels " + pair + " d7 G0" for pair in "b be,b g".split(",")],
)
add(
    "34ab",
    abelian,
    *["ab_kernels " + pair + " d8 G0" for pair in "be b,g b".split(",")],
)

add(
    "34ab",
    abelian,
    "fi_check",
    "ab_analysis",
    "ab_article",
    "ab_dictionary",
    "gen_tables",
)
complex_rep = "stage34/complex_rep"
add("34cr", complex_rep, "tree_dict 2 3", "tree_dict 3 4", "cme_checks", "cme_w_check")
add(
    "34cr",
    complex_rep,
    "cr_kernels 2 3 b 1 g - 00 02 01 12 11 20",
    "cr_kernels 2 3 b - b - 00 00 00 01 00 10 00 11 01 00 01 01 01 10 01 11",
    "cr_kernels 2 3 b - be - 00 02 00 12 00 20 00 21 00 22 01 02 01 12 01 20 01 21 01 22 10 02 10 12 10 20 10 21 10 22 11 02 11 12 11 20 11 21 11 22",
    "cr_kernels 2 3 b - c - 00 00 00 01 00 10 00 11 01 00 01 01 01 10 01 11 10 00 10 01 10 10 10 11 11 00 11 01 11 10 11 11",
    "cr_kernels 2 3 b - g - 00 02 00 12 00 20 00 21 00 22 01 02 01 12 01 20 01 21 01 22 10 02 10 12 10 20 10 21 10 22 11 02 11 12 11 20 11 21 11 22",
    "cr_kernels 2 3 b - lb1 - 00 00 00 01 00 10 00 11 01 00 01 01 01 10 01 11",
    "cr_kernels 2 3 be 1 be - 02 20 20 02 22 22 02 22 22 20",
    "cr_kernels 2 3 be - b - 02 00 02 01 02 10 02 11 12 00 12 01 12 10 12 11 20 00 20 01 20 10 20 11 21 00 21 01 21 10 21 11 22 00 22 01 22 10 22 11",
    "cr_kernels 2 3 be - b 2 02 00 02 01 22 00 20 11",
    "cr_kernels 2 3 be - be - 02 02 02 12 02 20 02 21 02 22 12 02 12 12 12 20 12 21 12 22 20 02 20 12 20 20 20 21 20 22 21 02 21 12 21 20 21 21 21 22 22 02 22 12 22 20 22 21 22 22",
    "cr_kernels 2 3 be - c - 02 00 02 01 02 10 02 11 12 00 12 01 12 10 12 11 20 00 20 01 20 10 20 11 21 00 21 01 21 10 21 11 22 00 22 01 22 10 22 11",
    "cr_kernels 2 3 be - g - 02 02 02 12 02 20 02 21 02 22 12 02 12 12 12 20 12 21 12 22 20 02 20 12 20 20 20 21 20 22 21 02 21 12 21 20 21 21 21 22 22 02 22 12 22 20 22 21 22 22",
    "cr_kernels 2 3 c - b - 00 00 00 01 00 10 00 11 01 00 01 01 01 10 01 11 10 00 10 01 10 10 10 11 11 00 11 01 11 10 11 11",
    "cr_kernels 2 3 c - be - 00 02 00 12 00 20 00 21 00 22 01 02 01 12 01 20 01 21 01 22 10 02 10 12 10 20 10 21 10 22 11 02 11 12 11 20 11 21 11 22",
    "cr_kernels 2 3 c - c - 00 00 00 01 00 10 00 11 01 00 01 01 01 10 01 11 10 00 10 01 10 10 10 11 11 00 11 01 11 10 11 11",
    "cr_kernels 2 3 c - g - 00 02 00 12 00 20 00 21 00 22 01 02 01 12 01 20 01 21 01 22 10 02 10 12 10 20 10 21 10 22 11 02 11 12 11 20 11 21 11 22",
    "cr_kernels 2 3 g 1 be - 20 02 22 22 02 20 20 12",
    "cr_kernels 2 3 g - b - 02 00 02 01 02 10 02 11 12 00 12 01 12 10 12 11 20 00 20 01 20 10 20 11 21 00 21 01 21 10 21 11 22 00 22 01 22 10 22 11",
    "cr_kernels 2 3 g - be - 20 02 02 02 02 12 02 20 02 21 02 22 12 02 12 12 12 20 12 21 12 22 20 12 20 20 20 21 20 22 21 02 21 12 21 20 21 21 21 22 22 02 22 12 22 20 22 21 22 22",
    "cr_kernels 2 3 g - be 2 20 02 22 22 02 20 20 12",
    "cr_kernels 2 3 g - c - 02 00 02 01 02 10 02 11 12 00 12 01 12 10 12 11 20 00 20 01 20 10 20 11 21 00 21 01 21 10 21 11 22 00 22 01 22 10 22 11",
    "cr_kernels 2 3 g - g - 02 02 02 12 02 20 02 21 02 22 12 02 12 12 12 20 12 21 12 22 20 02 20 12 20 20 20 21 20 22 21 02 21 12 21 20 21 21 21 22 22 02 22 12 22 20 22 21 22 22",
    "cr_kernels 2 3 lb1 - b - 00 00 00 01 00 10 00 11 01 00 01 01 01 10 01 11 10 00 10 01 10 10 10 11 11 00 11 01 11 10 11 11",
    "cr_kernels 2 3 lb1 - be - 00 02 01 12 10 20 11 22 00 22",
    "cr_kernels 2 3 lb1 - c - 00 00 01 10 10 01 01 11",
    "cr_kernels 2 3 lb1 - g - 00 02 01 12 10 20 11 22 00 22",
    "cr_kernels 2 3 lb1 - lb2 - 00 00 01 10 10 01 01 11",
    "cr_kernels 2 3 g - be - 02 02 02 12 02 20 02 21 02 22 12 02 12 12 12 20 12 21 12 22 20 02 20 12 20 20 20 21 20 22 21 02 21 12 21 20 21 21 21 22 22 02 22 12 22 20 22 21 22 22 --su",
    "cr_kernels 3 4 be - be - 03 03 03 13 03 23 03 30 03 31 03 32 03 33 13 03 13 13 13 23 13 30 13 31 13 32 13 33 23 03 23 13 23 23 23 30 23 31 23 32 23 33 30 03 30 13 30 23 30 30 30 31 30 32 30 33 31 03 31 13 31 23 31 30 31 31 31 32 31 33 32 03 32 13 32 23 32 30 32 31 32 32 32 33 33 03 33 13 33 23 33 30 33 31 33 32 33 33 --su",
    "cr_kernels 3 4 g - be - 03 03 03 13 03 23 03 30 03 31 03 32 03 33 13 03 13 13 13 23 13 30 13 31 13 32 13 33 23 03 23 13 23 23 23 30 23 31 23 32 23 33 30 03 30 13 30 23 30 30 30 31 30 32 30 33 31 03 31 13 31 23 31 30 31 31 31 32 31 33 32 03 32 13 32 23 32 30 32 31 32 32 32 33 33 03 33 13 33 23 33 30 33 31 33 32 33 33 --su",
    "cr_s0ct 2 3 be be 02 20 12 21",
    "cr_s0ct 2 3 g be 20 02 21 12 02 20 12 21 22 22 20 20",
    "cr_s0ct 2 3 g g 20 02 21 12 22 22",
)
for pair in ("0 2", "1 2", "2 0", "2 1", "2 2"):
    add("34cr", complex_rep, "cr_bulk 2 3 " + pair, "bulk_redef 2 3 " + pair)
add(
    "34cr",
    complex_rep,
    "compare",
    "wdep",
    "wfit",
    "ct_analysis",
    "ct_fit",
    "gap4_table",
    "ao_table",
)

sigma = "stage34/gauge_family"
add("34sigma", sigma, "sigma_free", "sigma_engine", "bulk_sigma matter", "bulk_post")
add("34sigma", "stage60", "bulk34")
for mode in ("op", "s0"):
    for cols in (
        "open 0 1 0 1",
        "open 0 0 1 1",
        "open 0 0 0 0",
        "opengauge 0 1 0 0 1 0",
    ):
        add("34sigma", sigma, "cr_sigma " + mode + " g - be - " + cols)
for args in (
    "g - be - gauge --fullcheck",
    "g - be - matter --checkzero",
    "g 1 be - gauge",
    "g - be 1 gauge",
    "c - c - matter",
    "c - g - matter",
    "c - be - matter",
    "c - b - matter",
    "g - g - matter",
    "be - be - matter",
    "b - g - matter",
    "b - be - matter",
    "c 1 c 2 matter",
    "c 1 c - matter",
    "c 1 g - matter",
    "c 1 be - matter",
    "c 1 b - matter",
):
    add("34sigma", sigma, "op_sigma " + args)
    if not args.endswith("--fullcheck"):
        add("34sigma", sigma, "s0ct_sigma " + args.split(" --")[0])
    if args.startswith("c 1"):
        add("34sigma", sigma, "base_runs op " + args, "base_runs s0 " + args)
parts = [format(i, "04b") for i in range(16)]
add(
    "34sigma",
    sigma,
    *["part " + c for c in parts],
    "merge_parts "
    + " ".join("out/bb_parts/opsig_b_b_matter_cfg" + c + ".json" for c in parts),
    "s0ct_sigma b - b - matter",
    "s0ct_sigma b - b - matter --cut",
)
add(
    "34assembly",
    sigma,
    "analysis_sigma",
    *[
        "analysis_sigma " + t
        for t in "b_b b_be b_g be_be c1_b c1_be c1_c c1_c2 c1_g c_b c_be c_c c_g g1_be g_be g_be1 g_g".split()
    ],
    "log_structure",
    "decompose_logs c::b:",
    "logs_table",
    "ch61_open",
    "closure_nonclosed b_b",
    "scan_g_parity",
)
add(
    "34assembly",
    sigma,
    *[
        "transport_fit " + x
        for x in ("b::b:", "b::be:", "b::g:", "c:1:b:", "c::b:", "g:1:be: g::be:1")
    ],
)

add(
    "35dr",
    "stage35/ch03_explicit",
    "t1_ff",
    "t2_ff_deriv",
    "t3_g3 f1",
    "t3_g3 cf",
    "t4_ff_g3",
    "t5_ct",
    "t6_cf_deriv",
)
heat = "stage35/ch06_explicit"
basic = [x + "_" + y for x in ("b", "be", "c", "g") for y in ("b", "be", "c", "g")]
more = "g_l1 l1_b l1_be l1_c l1_g l1_l2 l2_b l2_be l2_g".split()
jet = "c1_b c_b1 g_be1 g1_be g_be12 g1_be2 g12_be".split()


def table(name):
    return "out/pg_" + name + ("_gauge" if name in jet else "_matter") + "_B.json"


for tag in basic + more:
    add(
        "35heat", heat, "pergraph " + tag.replace("_", " ") + " --cfg B --theory matter"
    )
for tag in jet + ["g_be"]:
    x, y = tag.split("_")
    X, Y = x.rstrip("12"), y.rstrip("12")
    flags = (" --dX " + x[len(X) :] if X != x else "") + (
        " --dY " + y[len(Y) :] if Y != y else ""
    )
    add("35heat", heat, f"pergraph {X} {Y} --cfg B --theory gauge" + flags)
add(
    "35heat",
    heat,
    "analyze_pairs " + " ".join(map(table, basic)),
    "analyze_general "
    + " ".join(map(table, more + ["c1_b", "g1_be", "g_be12", "g_be1"])),
    "transport " + " ".join(map(table, basic + more)),
    "raw_decomp " + " ".join(map(table, ["c_b", "g_be", "b_c", "be_g"])),
    "fan_check "
    + " ".join(
        table(x)
        + ":"
        + (table("c_b") if x.startswith("c") else "out/pg_g_be_gauge_B.json")
        for x in jet
    ),
)
for pair in (
    "g be",
    "c b",
    "g be",
    "c g",
    "c be",
    "b g",
    "b be",
    "c c",
    "g g",
    "be be",
    "b b",
):
    mode = "gauge" if pair == "g be" and "35ct" not in JOBS else "matter"
    args = " - ".join(pair.split()) + " - " + mode
    add("35ct", heat, "ct_step13_operator " + args + " --no-triangle-cut")
    if pair in ("g be", "c b", "b g", "b be"):
        add("35ct", heat, "ct_step13_s0ct " + args)
add(
    "35cov",
    heat,
    *[
        "covd_pairs A " + s
        for s in (
            "G0 g be",
            "GS g be",
            "GS c b",
            "GS g b",
            "GS be b",
            "GS be be",
            "GS b b",
        )
    ],
)
add(
    "36heat",
    "stage36/ch6_0_3",
    "c135_checks",
    "ch6_0_audit",
    "ch6_3_allpairs",
    "pairing_sign",
    "bubbles_census",
    "render_primitives",
    "make_tables",
    "reconcile_stage35",
)


maj = "stage36/ch3_1_4"


def lines(name):
    return [
        line.strip()
        for line in (Path(__file__).resolve().parents[1] / maj / name)
        .read_text()
        .splitlines()
        if line.strip() and not line.startswith("#")
    ]


add("36maj", maj, "t0_free", "t1_delta_brst")
for name in ("jobs_A.txt", "jobs_H_chunk.txt"):
    add(
        "36maj",
        maj,
        *["majrun " + line for line in lines(name) if line != "A f f L.V DS"],
    )
add(
    "36maj",
    maj,
    "majrun merge A f f L.V DS 4",
    "majrun merge H f f L.V DS 4",
    "majcompare A",
    "majcompare H",
    "diagrams A",
    "diagrams H",
    "t3_kernel_fhat_phib",
    "t4_box_ibp",
    "t5_taylor A 4",
    "t5_taylor H 4",
)
# The recorded list omits the unmixed order-two input of g3fin.
add("36maj", maj, "g3run A O1 2 L 0")
for name in ("jobs_g3_A.txt", "jobs_g3c.txt", "jobs_g3_H.txt"):
    add("36maj", maj, *["g3run " + line for line in lines(name)])
add(
    "36maj",
    maj,
    "t2_coincident A",
    "fincount A",
    "g3fin A",
    "g3eom A",
    "g3fin_decomp A",
    "g3antifield A",
    "g3analyze A O1",
    "g3kappa A",
    "g3basis A",
    "g3class A",
    "g3kappa H",
    "g3basis H",
)

jets = "stage36/ch6_2_4_5"
for pair in (
    "g 1 be -",
    "g - be 1",
    "g 1 be 2",
    "c 1 b -",
    "c - b 1",
    "c 1 b 2",
    "g 1 b -",
    "g - b 1",
    "g 1 b 2",
    "g - be -",
    "c - b -",
    "g - b -",
):
    add(
        "36jets",
        jets,
        "ch62_op " + pair + " gauge --gauge G0",
        "ch62_op " + pair + " gauge --gauge GS --cut-only",
    )
    if "1" in pair:
        suffix = " --spec spec2 --ca 2" if pair == "g 1 b 2" else ""
        add("36jets", jets, "ch62_s0ct " + pair + " gauge" + suffix)
for pair in ("b g", "be g", "g be", "g b", "c b", "b c"):
    add("36jets", jets, "ch64_gauge3 " + pair + " A --gauges G0,GS")
for pos in ("left", "middle", "right"):
    add(
        "36jets",
        jets,
        "ch64_gauge3 b b A --gauges G0,GS --positions "
        + pos
        + " --insertions none --tag _graphs --pure",
    )
add(
    "36jets",
    jets,
    "ch65_species",
    "ch65_pac_cycles --polygons-only",
    "ch65_pac_cycles",
    "ch65_pac_cycles --polygons-only --m4-only",
)
for pair in ("g 1 be -", "g 1 be 2"):
    add(
        "36jets",
        jets,
        "ch62_op " + pair + " matter --gauge G0",
        "ch62_s0ct " + pair + " matter",
    )
for pair in ("c b --dY 1", "c b --dX 1 --dY 2", "g b --dY 1"):
    add(
        "36jets", jets, "ch62_pergraph " + pair + " --cfg B --theory gauge --no-bubbles"
    )
add(
    "36jets",
    jets,
    "check_cut_scaling",
    "ch64_closed c b",
    "ch64_closed g b",
    "ch64_closed g be",
)

JOBS["26test"] = JOBS["26two"][:5]

deriv = "stage38/deriv_g3"
add(
    "38open",
    deriv,
    "run_pat 3 - -",
    "chk_00",
    "ana38 0",
    *[
        "run_pat " + order + " " + x
        for x in ("0 -", "- 0", "1 -")
        for order in ("2", "3")
    ],
    "ana38 A 0",
    "ana38 B 0",
    "ana38 A 1",
    "chk_basis",
    "chk_curl 0",
    "chk_joint 0 0 total",
    "chk_joint 0 0 two",
    "chk_joint 0 0 two all",
    "chk_qexact 0 0",
)
for tag in ("A", "B"):
    add(
        "38open",
        deriv,
        *(stem + " " + tag + " 0" for stem in ("ana38_sub", "chk_qexact", "chk_quot")),
        *["chk_joint " + tag + " 0 two" + w for w in ("", " all", " nat", " prime")],
    )
add("38open", "stage38/ff_g4_open", "chk_g3", "chk_sym", "ana_g4_open", "ana_g4_fam")
add(
    "38ghost",
    deriv + "/ghost",
    "run_ghost control",
    *[
        "run_ghost " + order + " " + x
        for x in ("- -", "0 -", "- 0")
        for order in ("2", "3")
    ],
    "ghost38 0 0",
    "ghost38 A 0",
    "ghost_obs A 0",
    "ghost_obs B 0",
    "ghost_min A 0",
    "ghost_min B 0",
    "ghost_cov",
    "chk_total",
    "jet_check 0 1 2 5 3 6 3 3 0 7 6 4",
    "verdict --write",
    "verdict",
)
add(
    "38xi",
    "stage38/s0_algebra",
    "jet",
    "check_s1prime",
    "check_cf",
    "check_cf_old",
    "check_wch",
)
add(
    "38xi",
    "stage38/xi2_classes",
    "calib_m5_m6",
    "run_P",
    "analyze_P",
    "analytic_P2P3",
    "analytic_P1",
    "enumerate_classes 6",
    "enumerate_classes 9",
    "run_extra",
    "analytic_P4",
    "analyze_extra",
    "basis_LLdV",
    "run_m5V",
)

fp = "stage26"
add(
    "26fp",
    fp,
    "test_angular_product",
    "test_delta",
    *["run_fp " + seq for seq in ("f f", "f lb0", "lb0 f", "f lb1", "lb1 f")],
    *[
        "run_fp " + seq + (" --xi2" if "c" in seq else "")
        for seq in (
            "f c",
            "c f",
            "lb0 lb0",
            "lb0 lb1",
            "lb1 lb0",
            "lb1 lb1",
            "lb0 c",
            "lb1 c",
            "c lb0",
            "c lb1",
            "c c",
        )
    ],
    "test_tables",
)
add(
    "26matter",
    fp,
    *[
        "run_mfp " + seq
        for seq in (
            "f phib g2 Sb.L",
            "phib f g2 Sb.L",
            "f Psi g2 LP.L",
            "f Psi gyb Sb.Sb",
            "Psi f g2 LP.L",
            "Psi f gyb Sb.Sb",
            "Psi Psi gyb Sb.L",
            "Psi phib g2 L.L",
            "phib Psi g2 L.L",
            "f f g2 Sb.LP L.V",
            "f lb0 g2 L.L",
            "phib phib g2 L.L Sb.L",
        )
    ],
    "test_matter_tables",
)
add("26split", fp, "split_density")
chiral = "stage26/chiral"
source = Path(__file__).resolve().parents[1] / chiral / "runlog/jobs_all.txt"
tasks26 = source.read_text().splitlines()
assert len(set(tasks26)) == len(tasks26) == 510
add("26sterile", chiral, *["srun " + seq for seq in tasks26])
add(
    "26chiral", chiral, "ncell", "test_ncell_ibp", "nall", "ntaylor gen 6", "mechanisms"
)
JOBS["26chiral"].append((chiral, "ntaylor.py", "gen", "4", "f phib:P", "phib:P Psi:P"))
add(
    "26early",
    chiral,
    *[
        "crun su3_3_3b " + seq
        for seq in (
            "f phib:P1 SbP1.L",
            "phib:P1 f SbP1.L",
            "f Psi:P1 LP1.L",
            "Psi:P1 f LP1.L",
            "phib:P1 Psi:P1 L.L",
            "Psi:P1 phib:P1 L.L",
            "f f L.V SbP1.LP1",
        )
    ],
)
JOBS["26early"] += [
    (chiral, "gcompare.py", "su3_3_3b", "f phib:P1", "phib:P1 f"),
    (chiral, "ntaylor.py", "su3_3_3b", "3", "f phib:P1"),
    (chiral, "ntaylor.py", "su3_3_3b", "4"),
]

gauge_path = "stage36/ch7_1"
add(
    "36path",
    gauge_path,
    "marked_lines",
    "k2_test",
    "calib_bubble",
    "oneloop_run t c fhat",
    "oneloop_run t phib psihat",
    "oneloop_check t c fhat",
    "oneloop_check t psihat fhat",
    "logcheck t --skip=fhat,fhat",
    "logcheck tp --skip=fhat,fhat",
    "single_letter",
)
add(
    "36marks",
    gauge_path,
    "scan_marked 0 b,b,b 1 planeD Pp,R d0bbb 3/11",
    "scan_marked 1,2 b,b,b 1 planeD Pp,R d12bbb 3/11",
    "scan_marked 0,1,2 b,b,b 2 planeD Pp,R seg2bbb 3/11",
    "scan_marked 0,1,2 b,b,b;c,b,b;g,b,be 1 plane S Sseg1",
    "scan_marked 0,1,2 b,b,b;c,b,b;g,b,be 2 plane S Sseg2",
    "scan_marked 0 b,b,b 1 generic Pp,R test2 3/11",
    "scan_marked 0 b,b,b 1 plane S test",
    "assemble",
)
add("36ff", gauge_path, "logcheck --curvatures")
add("27one", "stage27", "onesite_check")

add(
    "36der",
    "stage36/ch3_2_3_5",
    "run_deriv --patterns 7",
    "ana_deriv",
    "chk_stage35_deriv",
)

add("72components", deriv, "run_pat 2 - 1", "run_pat 3 - 1")
add(
    "72components",
    deriv + "/ghost",
    *[
        "run_ghost " + order + " " + pattern
        for pattern in ("1 -", "- 1")
        for order in ("2", "3")
    ],
)
add("36analysis", "stage60", "assemble36 gauge", "assemble36 matter")

add("36initial", jets, "ch65_pac_cycles --polygons-only --first-colours")
add("36cache", "stage60", "cache36")
add("34variants", "stage60", "variants")

# Dependency-closed command sets. Distinct sets can run in separate empty trees.
PLANS = {
    "ordinary": "26fp 26matter 26split 26sterile 26chiral 26early 26two 27one",
    "finite": "27 28 29 31sign 31q2 31C135 31fitC135 31preC111 31C111 32 33bm 39 40 41",
    "planar": "31hol 31sym 31integral",
    "gauge": "31op 33ring 34sigma 34assembly 34variants",
    "representations": "34ab 34cr",
    "derivatives": "35dr 35heat 36heat 35ct 35cov 36dr 36der",
    "majorana": "36maj",
    "connections": "36jets 36analysis 36initial",
    "path": "36path 36marks 36ff 36cache",
    "extended": "37 38open 38ghost 38xi 72components",
}
PLANS = {name: line.split() for name, line in PLANS.items()}
PLANS["all"] = [job for plan in PLANS.values() for job in plan]
assert set(JOBS) - set(PLANS["all"]) == {"26test", "31fitC111", "31fitpreC111"}
assert len(set(PLANS["all"])) == len(PLANS["all"])
