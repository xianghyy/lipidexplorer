import sys
from pathlib import Path
import pptx
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN

OUTPUT_DIR = Path("/data1/xiahy/software")

def build_full_nature_pptx(output_path: Path):
    prs = pptx.Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank_layout = prs.slide_layouts[6]

    # Shared palette & styling constants
    BG_WHITE = RGBColor(255, 255, 255)
    CARD_BG = RGBColor(248, 250, 252)
    BORDER_LIGHT = RGBColor(226, 232, 240)
    BORDER_DARK = RGBColor(203, 213, 225)
    TEXT_MAIN = RGBColor(15, 23, 42)
    TEXT_SUB = RGBColor(51, 65, 85)
    TEXT_MUTED = RGBColor(100, 116, 139)

    SLATE_PRI = RGBColor(71, 85, 105)
    SLATE_LIGHT = RGBColor(241, 245, 249)
    SLATE_BORDER = RGBColor(203, 213, 225)

    BLUE_PRI = RGBColor(37, 99, 235)
    BLUE_LIGHT = RGBColor(239, 246, 255)
    BLUE_BORDER = RGBColor(191, 219, 254)

    PURPLE_PRI = RGBColor(124, 58, 237)
    PURPLE_LIGHT = RGBColor(245, 243, 255)
    PURPLE_BORDER = RGBColor(221, 214, 254)

    AMBER_PRI = RGBColor(217, 119, 6)
    AMBER_LIGHT = RGBColor(255, 251, 235)
    AMBER_BORDER = RGBColor(253, 230, 138)

    EMERALD_PRI = RGBColor(5, 150, 105)
    EMERALD_LIGHT = RGBColor(236, 253, 245)
    EMERALD_BORDER = RGBColor(167, 243, 208)

    RED_PRI = RGBColor(220, 38, 38)
    RED_LIGHT = RGBColor(254, 242, 242)

    FONT_TITLE = "Helvetica"
    FONT_BODY = "Arial"

    def add_slide_header(slide, slide_num, slide_title, subtitle, tag="NATURE FIGURE 1"):
        tb = slide.shapes.add_textbox(Inches(0.6), Inches(0.35), Inches(12.133), Inches(0.85))
        tf = tb.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        
        p0 = tf.paragraphs[0]
        p0.text = f"{tag} • SLIDE {slide_num}".upper()
        p0.font.name = FONT_BODY
        p0.font.size = Pt(8.5)
        p0.font.bold = True
        p0.font.color.rgb = BLUE_PRI
        p0.space_after = Pt(2)

        p1 = tf.add_paragraph()
        p1.text = slide_title
        p1.font.name = FONT_TITLE
        p1.font.size = Pt(16)
        p1.font.bold = True
        p1.font.color.rgb = TEXT_MAIN
        p1.space_after = Pt(2)

        p2 = tf.add_paragraph()
        p2.text = subtitle
        p2.font.name = FONT_BODY
        p2.font.size = Pt(9.5)
        p2.font.color.rgb = TEXT_MUTED

    # =========================================================================
    # SLIDE 1: 全局全景主流程图 (LipidExplorer ➜ GNN ➜ Arbitrator ➜ Lipidagent)
    # =========================================================================
    s1 = prs.slides.add_slide(blank_layout)
    add_slide_header(
        s1, 1, 
        "全局全景主流程图 (LipidExplorer ➜ GNN ➜ Arbitrator ➜ Lipidagent)",
        "Nature Fig. 1 Panel a | End-to-end multi-stage lipid identification & physical-neural evidence arbitration pipeline"
    )

    # Top 5 Pipeline Stages
    stage_w = Inches(2.26)
    stage_h = Inches(3.2)
    stage_top = Inches(1.35)
    stage_gap = Inches(0.2)
    stage_start = Inches(0.6)

    stages_s1 = [
        ("Raw LC-MS/MS", "INPUT DATA", SLATE_PRI, SLATE_LIGHT, SLATE_BORDER, [
            ("Precursor Ion", "m/z, RT, Ion polarity (+/-)"),
            ("Centroid MS2", "Peak list (m/z, intensity)"),
            ("Core Challenge", "Chimeric co-isolation & low abundance peaks masked by 100% interferents"),
            ("Data Contract", "Strict schema validation before search")
        ]),
        ("LipidExplorer", "STAGE 1: RULE ENGINE", BLUE_PRI, BLUE_LIGHT, BLUE_BORDER, [
            ("Knowledge Asset", "libraryadd.xml (517 rules, 20 adducts, 205 groups, 10,089 product ions)"),
            ("Numba JIT Kernel", "Precursor binary search in 10 ppm; dynamic chain enumeration"),
            ("In-silico Scoring", "C0 headgroup, C1 chain, NL losses"),
            ("Core Output", "Ordinary CSA candidate pool & baseline continuous scores b_C")
        ]),
        ("Relational GNN", "STAGE 1.5: RERANKER", PURPLE_PRI, PURPLE_LIGHT, PURPLE_BORDER, [
            ("Candidate Graph", "P/F/R/C local heterogeneous graphs; zero cross-candidate leakage"),
            ("Spectrum FiLM", "Permutation-equivariant Transformer + FiLM spectrum-conditioned GNN"),
            ("Dual Pooling", "Branch 1: target fragments h_C^F\nBranch 2: unexplained base peak z_unexp"),
            ("Candidate Fusion", "s_C = f(b_C) + λ·r_C; Annealed LogSumExp ➜ HardMax CSA winner")
        ]),
        ("Universal Arbitrator", "STAGE 2: PHYSICAL COURT", AMBER_PRI, AMBER_LIGHT, AMBER_BORDER, [
            ("10 Specialists", "Dedicated courts for 534 lipid classes (PC, PE, Acidic-PL, TG, Cer, SM...)"),
            ("Physical Dossier", "Headgroup proof, dual-chain mass balance closure, carboxylate ions"),
            ("Tier 1 Protection", "Tier 1 (both chains confirmed) CANNOT be overthrown by Tier 3/4!"),
            ("Isobar Resolution", "PE[-H]- vs PC[-CH3]- (0.0000 Da) court; LIPID MAPS shorthand fold")
        ]),
        ("LipidAgent", "STAGE 3: AUTONOMOUS AI", EMERALD_PRI, EMERALD_LIGHT, EMERALD_BORDER, [
            ("Autonomous ReAct", "Multi-agent tool dispatch & scientific audit"),
            ("Verifiable Claims", "Claim-to-peak provenance audit trail"),
            ("Visual Verification", "Interactive MS2 mirror plot generation"),
            ("Final Delivery", "Grade A/B/C/D confidence grading with publication JSON dossier")
        ])
    ]

    for idx, (st_name, st_role, c_pri, c_bg, c_bd, items) in enumerate(stages_s1):
        x = stage_start + idx * (stage_w + stage_gap)
        card = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, x, stage_top, stage_w, stage_h)
        card.fill.solid()
        card.fill.fore_color.rgb = c_bg
        card.line.color.rgb = c_bd
        card.line.width = Pt(1.2)

        tf = card.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.1)

        p = tf.paragraphs[0]
        p.text = st_name
        p.font.name = FONT_TITLE
        p.font.size = Pt(11)
        p.font.bold = True
        p.font.color.rgb = c_pri
        p.space_after = Pt(2)

        p_r = tf.add_paragraph()
        p_r.text = st_role
        p_r.font.name = FONT_BODY
        p_r.font.size = Pt(7)
        p_r.font.bold = True
        p_r.font.color.rgb = c_pri
        p_r.space_after = Pt(6)

        for k, v in items:
            pk = tf.add_paragraph()
            pk.text = f"• {k}:"
            pk.font.name = FONT_TITLE
            pk.font.size = Pt(7.5)
            pk.font.bold = True
            pk.font.color.rgb = TEXT_MAIN
            
            pv = tf.add_paragraph()
            pv.text = f"   {v}"
            pv.font.name = FONT_BODY
            pv.font.size = Pt(7)
            pv.font.color.rgb = TEXT_SUB
            pv.space_after = Pt(3)

        if idx < len(stages_s1) - 1:
            cx = x + stage_w
            conn = s1.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, cx, stage_top + stage_h / 2, cx + stage_gap, stage_top + stage_h / 2)
            conn.line.color.rgb = c_pri
            conn.line.width = Pt(2)

    # Bottom 3 Comparison / Paradigm Cards
    bot_y = Inches(4.75)
    bot_h = Inches(2.35)
    bot_w = Inches(3.91)
    bot_gap = Inches(0.2)

    bottom_cols = [
        ("Traditional Database Search Engines", "STATUS QUO / CEILINGS", RED_PRI, RED_LIGHT, [
            ("Chimeric Peak Blindness", "Matches only theoretical hits; ignores 100% intensity co-isolated chimeric base peaks."),
            ("Frankenstein Candidate Fusion", "Maxes neural fragment scores across CSA, then adds Rule score: creates non-existent hybrid molecules."),
            ("sn-Position Over-Annotation", "Hallucinates stereospecific sn-1/sn-2 positions when MS2 cannot physically resolve them."),
            ("Tied Candidate Deadlocks", "Unable to break ties between isomeric candidate species with identical rule scores.")
        ]),
        ("Candidate-Local Relational GNN Reranker", "NEURAL RESIDUAL BREAKTHROUGHS", PURPLE_PRI, PURPLE_LIGHT, [
            ("Strict Subgraph Isolation", "Candidate-local graphs: 0 cross-candidate edges. Completely eliminates false information leakage."),
            ("Dual-Branch Attention Pooling", "Branch 2 focuses 72% attention on unexplained base peaks, heavily penalizing chimeric false positives."),
            ("Honest Candidate-Level Fusion", "s_C = f(b_C) + λ·tanh(q_C - mean(q)): ensures candidate gets only its own physical+neural score."),
            ("Annealed LogSumExp Pooling", "Eliminates 80% gradient starvation during training, converging to crisp HardMax winner at inference.")
        ]),
        ("Universal Evidence Arbitrator & Agent", "PHYSICAL EVIDENCE SAFEGUARDS", EMERALD_PRI, EMERALD_LIGHT, [
            ("Tier 1 Physical Protection", "Constitutional law: Candidates with confirmed dual chains + closed mass balance cannot be overthrown!"),
            ("0.0000 Da Isobar Court", "Resolves PE[-H]- vs PC[-CH3]- identical formula deadlocks using class-specific headgroup ion logic."),
            ("LIPID MAPS 2020 Standardization", "Folds unresolved isomers into species level (PC 34:1) to guarantee zero false over-annotation."),
            ("Autonomous Claim Provenance", "LipidAgent delivers transparent, fully auditable mirror plot visualizer for human expert review.")
        ])
    ]

    for idx, (col_title, col_tag, c_pri, c_bg, col_items) in enumerate(bottom_cols):
        bx = stage_start + idx * (bot_w + bot_gap)
        card = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, bx, bot_y, bot_w, bot_h)
        card.fill.solid()
        card.fill.fore_color.rgb = c_bg
        card.line.color.rgb = c_pri
        card.line.width = Pt(1.2)

        tf = card.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.1)

        p = tf.paragraphs[0]
        p.text = col_title
        p.font.name = FONT_TITLE
        p.font.size = Pt(10)
        p.font.bold = True
        p.font.color.rgb = c_pri
        p.space_after = Pt(2)

        pt = tf.add_paragraph()
        pt.text = col_tag
        pt.font.name = FONT_BODY
        pt.font.size = Pt(7)
        pt.font.bold = True
        pt.font.color.rgb = c_pri
        pt.space_after = Pt(5)

        for k, v in col_items:
            pk = tf.add_paragraph()
            pk.text = f"• {k}: "
            pk.font.name = FONT_TITLE
            pk.font.size = Pt(7.5)
            pk.font.bold = True
            pk.font.color.rgb = TEXT_MAIN
            
            # append description
            run = pk.add_run()
            run.text = v
            run.font.name = FONT_BODY
            run.font.bold = False
            run.font.color.rgb = TEXT_SUB
            pk.space_after = Pt(3)

    # =========================================================================
    # SLIDE 2: 子系统细节一：LipidExplorer 科学计算与确定性规则引擎
    # =========================================================================
    s2 = prs.slides.add_slide(blank_layout)
    add_slide_header(
        s2, 2,
        "子系统细节一：LipidExplorer 科学计算与确定性规则引擎",
        "Nature Fig. 1 Panel b | High-throughput in-silico fragmentation, Numba JIT acceleration & baseline scoring"
    )

    card_w = Inches(2.88)
    card_h = Inches(5.75)
    card_top = Inches(1.35)
    card_gap = Inches(0.2)
    card_start = Inches(0.6)

    s2_modules = [
        ("Rule Knowledge Asset", "LIBRARYADD.XML SPECIFICATION", BLUE_PRI, BLUE_LIGHT, [
            ("517 Curated Rules", "Comprehensive lipid fragmentation rules compiled from authoritative MS/MS literature and LipidPhorum."),
            ("20 Ionization Adducts", "[M+H]+, [M+Na]+, [M+NH4]+, [M+HCOO]-, [M-H]-, [M+CH3COO]-, [M-CH3]-, [M+Cl]-, etc."),
            ("205 Substituent Groups", "Fatty acyl chains, alkyl ethers, alkenyl plasmalogens, sterols, and complex sugar headgroups."),
            ("10,089 Product Ions", "Exact mass database computed with single-isotope chemical composition."),
            ("Hierarchical Ontologies", "Structured mapping from Category (GP, GL, SP, ST, PR, FA) down to 534 subclasses.")
        ]),
        ("Numba JIT Precursor Index", "SUB-MILLISECOND BINARY FILTER", BLUE_PRI, BLUE_LIGHT, [
            ("Binary Search Tree", "Numba compiled binary mass index searching within ±10 ppm precursor tolerance."),
            ("Sub-ppm Resolution", "Computes ppm delta error: Δm = (m_exp - m_theo) / m_theo × 10^6."),
            ("Dynamic Chain Enum", "Combinatorial enumeration of carbon atoms (8 ≤ C ≤ 30) and double bonds (0 ≤ DB ≤ 8)."),
            ("High Throughput", "Processes >5,000 spectra per second per CPU core, scaling effortlessly to millions of DDA/DIA scans."),
            ("99.65% Top-20 Recall", "Empirically validated high-recall candidate retention on gold-standard NIST/LIPID MAPS spectra.")
        ]),
        ("In-silico Fragmentation", "THREE ORTHOGONAL MS/MS ROLES", BLUE_PRI, BLUE_LIGHT, [
            ("Headgroup C0 (Class)", "Defines lipid headgroup: m/z 184.0733 (PC/SM phosphocholine), m/z 153.0076 (glycerophosphate)."),
            ("Chain C1 (Acyl Chains)", "Carboxylate anions [RCOO]-, lysophospholipid fragments, and ketene neutral losses for sn-1/sn-2."),
            ("Neutral Loss NL", "Mechanistic fragment loss (-H2O, -NH3, -CO2, -hexose, -phosphocholine) validating cleavages."),
            ("Rule Context Attributes", "Tags fragments with supportive vs. required constraints, preventing false-positive matches."),
            ("Intensity Modeling", "Continuous intensity scaling matching empirical collision energy calibration curves.")
        ]),
        ("Baseline CSA Pool", "DETERMINISTIC SCORE & CONTRACT", BLUE_PRI, BLUE_LIGHT, [
            ("Continuous Scoring Function", "b_C = w_class·S_class + w_chain·S_chain + w_NL·S_NL + w_ms2·Score_ms2."),
            ("Deterministic Baseline", "No black-box hallucinations: b_C reflects undeniable physical fragment coverage."),
            ("Ordinary CSA Grouping", "Groups candidates sharing identical sum composition into CSA candidate clusters."),
            ("Zero Negative Leakage", "Strict candidate validation guarantees only chemically feasible structures enter neural stage."),
            ("Handover Contract", "Emits structured candidate metadata, theoretical fragments, and baseline score b_C to Relational GNN.")
        ])
    ]

    for idx, (m_title, m_tag, c_pri, c_bg, m_items) in enumerate(s2_modules):
        mx = card_start + idx * (card_w + card_gap)
        card = s2.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, mx, card_top, card_w, card_h)
        card.fill.solid()
        card.fill.fore_color.rgb = c_bg
        card.line.color.rgb = c_pri
        card.line.width = Pt(1.2)

        tf = card.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.12)

        p = tf.paragraphs[0]
        p.text = m_title
        p.font.name = FONT_TITLE
        p.font.size = Pt(11)
        p.font.bold = True
        p.font.color.rgb = c_pri
        p.space_after = Pt(2)

        pt = tf.add_paragraph()
        pt.text = m_tag
        pt.font.name = FONT_BODY
        pt.font.size = Pt(7)
        pt.font.bold = True
        pt.font.color.rgb = c_pri
        pt.space_after = Pt(8)

        for k, v in m_items:
            pk = tf.add_paragraph()
            pk.text = f"• {k}"
            pk.font.name = FONT_TITLE
            pk.font.size = Pt(8)
            pk.font.bold = True
            pk.font.color.rgb = TEXT_MAIN
            
            pv = tf.add_paragraph()
            pv.text = f"  {v}"
            pv.font.name = FONT_BODY
            pv.font.size = Pt(7.2)
            pv.font.color.rgb = TEXT_SUB
            pv.space_after = Pt(4)

        if idx < len(s2_modules) - 1:
            cx = mx + card_w
            conn = s2.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, cx, card_top + card_h / 2, cx + card_gap, card_top + card_h / 2)
            conn.line.color.rgb = c_pri
            conn.line.width = Pt(2)

    # =========================================================================
    # SLIDE 3: 子系统细节二：Universal Evidence Arbitrator 全域多阶段物理证据仲裁
    # =========================================================================
    s3 = prs.slides.add_slide(blank_layout)
    add_slide_header(
        s3, 3,
        "子系统细节二：Universal Evidence Arbitrator 全域多阶段物理证据仲裁",
        "Nature Fig. 1 Panel d | Multi-stage physical evidence court, isobar disambiguation & LIPID MAPS shorthand"
    )

    s3_phases = [
        ("Phase 1: Physical Dossier", "EVIDENCE COLLECTION & AUDIT", AMBER_PRI, AMBER_LIGHT, [
            ("10 Specialist Clusters", "Dedicated specialist dispatch covering all 534 lipid classes (PC, PE, Acidic-PL, Cer, SM, TG, FA...)."),
            ("Headgroup Proof", "Mandatory verification of class-defining headgroup diagnostic ions within 5 ppm."),
            ("Dual-Chain Carboxylate Anions", "Dual fatty acyl confirmation: [R1COO]- and [R2COO]- identified simultaneously in negative MS2."),
            ("Closed Mass Balance", "Strict mathematical constraint: Precursor_Mass = Headgroup + R1 + R2 + Adduct (within 5 ppm tolerance)."),
            ("Explained Spectral Energy", "Calculates explained intensity fraction: E_explained / E_total, exposing chimera interference.")
        ]),
        ("Phase 2: Constitutional Law", "TIER DEFENSE & CONFLICT COURTS", AMBER_PRI, AMBER_LIGHT, [
            ("Tier 1 Protection Law", "Constitutional rule: A candidate with both chains confirmed and closed mass balance CANNOT be overthrown by Tier 3/4!"),
            ("0.0000 Da Isobar Court", "Resolves PE[-H]- vs PC[-CH3]- identical nominal/exact mass deadlocks using headgroup ion courts (m/z 140.012 vs 168.043)."),
            ("PG vs BMP/LBPA Court", "Differentiates isobaric sn-glycerol isomers using characteristic sn-backbone fragmentation patterns."),
            ("TG Triacyl Mass Balance", "Verifies R1+R2+R3 neutral loss completeness in ammonium adducts [M+NH4]+ in positive mode."),
            ("Eliminating Hallucinations", "Blocks neural network over-confidence whenever physical evidence is violated.")
        ]),
        ("Phase 3: Bayesian Scoring", "PHYSICAL EVIDENCE POSTERIOR", AMBER_PRI, AMBER_LIGHT, [
            ("Bayesian Evidence Posterior", "P(Cand | MS2) ∝ P(MS2 | Cand) · P(Prior) based on rigorous physical likelihood ratios."),
            ("Unexplained Base Peak Penalty", "Applies heavy log-penalty if spectrum contains an unexplained base peak exceeding 50% relative intensity."),
            ("RT Drift Regularization", "Checks carbon-number vs. double-bond retention time curves: penalizes homologous series outliers."),
            ("Adduct Plausibility Filter", "Penalizes uncommon or physically improbable adduct formations in chosen mobile phase buffer."),
            ("LIPID MAPS 2020 Shorthand", "If MS2 intensity ratio does not surpass statistical threshold, strictly folds to Species Level: PC 34:1.")
        ]),
        ("Phase 4: Agent Delivery", "DECISION SYNTHESIS & AUDIT", AMBER_PRI, AMBER_LIGHT, [
            ("Quality Grade A", "Definitive Tier 1: Dual chains identified + mass balance closed + headgroup confirmed."),
            ("Quality Grade B", "Sum composition confirmed (e.g., PC 34:1), sn-position unresolved or co-eluting."),
            ("Quality Grade C", "Class-level identification confirmed, fatty acyl chains ambiguous or missing."),
            ("Quality Grade D", "Precursor mass match only, insufficient MS2 fragmentation evidence."),
            ("LipidAgent JSON Dossier", "Emits structured JSON evidence chain and generates interactive MS2 mirror plot visualizer.")
        ])
    ]

    for idx, (p_title, p_tag, c_pri, c_bg, p_items) in enumerate(s3_phases):
        px = card_start + idx * (card_w + card_gap)
        card = s3.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, px, card_top, card_w, card_h)
        card.fill.solid()
        card.fill.fore_color.rgb = c_bg
        card.line.color.rgb = c_pri
        card.line.width = Pt(1.2)

        tf = card.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.12)

        p = tf.paragraphs[0]
        p.text = p_title
        p.font.name = FONT_TITLE
        p.font.size = Pt(11)
        p.font.bold = True
        p.font.color.rgb = c_pri
        p.space_after = Pt(2)

        pt = tf.add_paragraph()
        pt.text = p_tag
        pt.font.name = FONT_BODY
        pt.font.size = Pt(7)
        pt.font.bold = True
        pt.font.color.rgb = c_pri
        pt.space_after = Pt(8)

        for k, v in p_items:
            pk = tf.add_paragraph()
            pk.text = f"• {k}"
            pk.font.name = FONT_TITLE
            pk.font.size = Pt(8)
            pk.font.bold = True
            pk.font.color.rgb = TEXT_MAIN
            
            pv = tf.add_paragraph()
            pv.text = f"  {v}"
            pv.font.name = FONT_BODY
            pv.font.size = Pt(7.2)
            pv.font.color.rgb = TEXT_SUB
            pv.space_after = Pt(4)

        if idx < len(s3_phases) - 1:
            cx = px + card_w
            conn = s3.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, cx, card_top + card_h / 2, cx + card_gap, card_top + card_h / 2)
            conn.line.color.rgb = c_pri
            conn.line.width = Pt(2)

    # =========================================================================
    # SLIDE 4: 子系统细节三：Relational GNN 深度重排图构建与模型架构
    # =========================================================================
    s4 = prs.slides.add_slide(blank_layout)
    add_slide_header(
        s4, 4,
        "子系统细节三：Relational GNN 深度重排图构建与模型架构",
        "Nature Fig. 1 Panel c | Candidate-local relational GNN, permutation-equivariant spectrum Transformer & dual pooling"
    )

    s4_modules = [
        ("Candidate Graph Construct", "P/F/R/C LOCAL HETEROGENEOUS GRAPH", PURPLE_PRI, PURPLE_LIGHT, [
            ("4 Distinct Node Types", "• P (Experimental peak sliced from Hpeak)\n• F (Theoretical fragment with chemical role)\n• R (Chain token: C, DB, Oxygen, bond-type)\n• C (Candidate root: class, subclass, adduct)"),
            ("6 Edge Types", "1. MATCH (P ↔ F bidirectional)\n2. RULE_PARENT (F ➜ F hierarchical)\n3. NEUTRAL_LOSS (F ➜ F elimination)\n4. USES_CHAIN (F ➜ R acyl dependency)\n5. C-F (C ➜ F structural root)\n6. C-R (C ➜ R composition root)"),
            ("Strict Subgraph Isolation", "Cross-candidate edges = 0. No information leakage across rival candidates."),
            ("Natural Shared-Peak Handling", "A chimeric peak P can connect to multiple candidate graphs naturally without cross-talk.")
        ]),
        ("Spectrum Transformer & GNN", "FiLM CONDITIONING & MESSAGE PASSING", PURPLE_PRI, PURPLE_LIGHT, [
            ("Spectrum Transformer", "Permutation-equivariant Transformer without positional embedding, outputting global zS [128] & Hpeak [Np, 128]."),
            ("FiLM Feature Modulation", "h_tilde = (1 + 0.1·tanh(γ)) ⊙ LN(h) + 0.1·tanh(β), where (γ, β) = MLP(zS). Conditions all graph nodes on global spectrum context."),
            ("Relational Multi-Head Attention", "α_uv = softmax( (Q_v)^T (K_u + K_rel[r] + W_ek e_uv) / √d ). 4 attention heads with edge-type specific biases."),
            ("Deep Fragment Context", "Pre-LN FFN + residual updating theoretical fragment representations HF [Nf, 128].")
        ]),
        ("Dual-Branch Attention Pool", "EXPLAINED VS. UNEXPLAINED SPECTRUM", PURPLE_PRI, PURPLE_LIGHT, [
            ("Branch 1: Target Fragments", "Query = zS, Key/Val = HF. Multi-head attention pools explained fragment representation h_C^F [128]."),
            ("Branch 2: Unexplained Peaks", "Multi-head attention pooling over unmatched experimental peaks yielding z_unexp [128]."),
            ("Chimera Penalization", "Empirical proof: Focuses 72.00% attention on unexplained 100% base peak, penalizing chimeric false candidates."),
            ("Compatibility Head", "q_C = MLP([h_C^F ; zS ; z_unexp]) (384D ➜ 1D). Masked to -inf if candidate explains zero peaks.")
        ]),
        ("Candidate Fusion & CSA Pool", "MONOTONIC FUSION ➜ CSA POOLING", PURPLE_PRI, PURPLE_LIGHT, [
            ("Candidate-Level Monotonic Fusion", "s_C = f_calib(b_C) + λ·tanh(q_C - mean(q)).\nStrictly eliminates Frankenstein CSA score borrowing! Each candidate gets an honest score."),
            ("Annealed LogSumExp Training", "S_H = τ·log ∑ exp(s_C / τ) (τ annealed 1.0 ➜ 0.2). Eliminates 80% gradient starvation: all chain candidates receive gradients."),
            ("Inference Mode HardMax", "S_H = max(s_C), winning_candidate_uid = argmax(s_C). Crisp, verifiable winner identification."),
            ("Listwise Ranking Loss", "L = [log ∑ exp(S_H/T) - log ∑_pos exp(S_H/T)] + 10^-2·λ^2. Breaks tied deadlocks safely.")
        ])
    ]

    for idx, (gm_title, gm_tag, c_pri, c_bg, gm_items) in enumerate(s4_modules):
        gx = card_start + idx * (card_w + card_gap)
        card = s4.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, gx, card_top, card_w, card_h)
        card.fill.solid()
        card.fill.fore_color.rgb = c_bg
        card.line.color.rgb = c_pri
        card.line.width = Pt(1.2)

        tf = card.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.12)

        p = tf.paragraphs[0]
        p.text = gm_title
        p.font.name = FONT_TITLE
        p.font.size = Pt(11)
        p.font.bold = True
        p.font.color.rgb = c_pri
        p.space_after = Pt(2)

        pt = tf.add_paragraph()
        pt.text = gm_tag
        pt.font.name = FONT_BODY
        pt.font.size = Pt(7)
        pt.font.bold = True
        pt.font.color.rgb = c_pri
        pt.space_after = Pt(8)

        for k, v in gm_items:
            pk = tf.add_paragraph()
            pk.text = f"• {k}"
            pk.font.name = FONT_TITLE
            pk.font.size = Pt(8)
            pk.font.bold = True
            pk.font.color.rgb = TEXT_MAIN
            
            pv = tf.add_paragraph()
            pv.text = f"  {v}"
            pv.font.name = FONT_BODY
            pv.font.size = Pt(7.2)
            pv.font.color.rgb = TEXT_SUB
            pv.space_after = Pt(4)

        if idx < len(s4_modules) - 1:
            cx = gx + card_w
            conn = s4.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, cx, card_top + card_h / 2, cx + card_gap, card_top + card_h / 2)
            conn.line.color.rgb = c_pri
            conn.line.width = Pt(2)

    # =========================================================================
    # SLIDE 5: Nature 正刊图版合集 (Figure 1: a, b, c, d 全景总览版)
    # =========================================================================
    s5 = prs.slides.add_slide(blank_layout)
    
    # Header
    h_box = s5.shapes.add_textbox(Inches(0.5), Inches(0.2), Inches(12.333), Inches(0.5))
    tf_h = h_box.text_frame
    tf_h.word_wrap = True
    p_h = tf_h.paragraphs[0]
    p_h.text = "Fig. 1 | End-to-end multi-stage physical-evidence and relational graph neural network framework for lipidomics."
    p_h.font.name = FONT_TITLE
    p_h.font.size = Pt(13)
    p_h.font.bold = True
    p_h.font.color.rgb = TEXT_MAIN

    # Panel a: Top Box
    p_a = s5.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.5), Inches(0.75), Inches(12.333), Inches(1.8))
    p_a.fill.solid()
    p_a.fill.fore_color.rgb = CARD_BG
    p_a.line.color.rgb = BORDER_LIGHT
    p_a.line.width = Pt(1)

    t_a = s5.shapes.add_textbox(Inches(0.65), Inches(0.8), Inches(11.5), Inches(0.3))
    p = t_a.text_frame.paragraphs[0]
    p.text = "a  End-to-end four-stage lipid identification and evidence arbitration pipeline"
    p.font.name = FONT_TITLE
    p.font.size = Pt(10)
    p.font.bold = True
    p.font.color.rgb = TEXT_MAIN

    sub_w = Inches(2.2)
    sub_h = Inches(1.25)
    sub_top = Inches(1.15)
    sub_gap = Inches(0.25)
    sub_start = Inches(0.65)

    stages_a = [
        ("Raw LC-MS/MS", "Input", RGBColor(100, 116, 139), RGBColor(241, 245, 249), "Precursor m/z, RT\nPolarity (+/-), Peaks\nBase Peak at m/z 1046"),
        ("Stage 1: LipidExplorer", "Deterministic Rule Engine", BLUE_PRI, BLUE_LIGHT, "libraryadd.xml (517 rules)\nNumba JIT Mass Index\nOrdinary CSA Pool b_C"),
        ("Stage 1.5: Relational GNN", "Candidate Reranker", PURPLE_PRI, PURPLE_LIGHT, "Heterogeneous Graph (P/F/R/C)\nFiLM GNN & Dual Pooling\ns_C = f(b_C) + λ·r_C"),
        ("Stage 2: Universal Arbitrator", "Physical Court", AMBER_PRI, AMBER_LIGHT, "10-Agent Specialist Dispatch\nTier 1 Defense & PE vs PC\nLIPID MAPS Shorthand"),
        ("Stage 3: LipidAgent", "Decision & API", EMERALD_PRI, EMERALD_LIGHT, "Traceable Claims Provenance\nMS2 Mirror Plot Visualizer\nGrade A/B/C/D Delivery")
    ]

    for idx, (title_st, tag_st, col_pri, col_bg, desc_st) in enumerate(stages_a):
        x_st = sub_start + idx * (sub_w + sub_gap)
        b_st = s5.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, x_st, sub_top, sub_w, sub_h)
        b_st.fill.solid()
        b_st.fill.fore_color.rgb = col_bg
        b_st.line.color.rgb = col_pri
        b_st.line.width = Pt(1)

        tf = b_st.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.06)
        
        p = tf.paragraphs[0]
        p.text = title_st
        p.font.name = FONT_TITLE
        p.font.size = Pt(8.5)
        p.font.bold = True
        p.font.color.rgb = col_pri
        p.space_after = Pt(2)

        p2 = tf.add_paragraph()
        p2.text = tag_st.upper()
        p2.font.name = FONT_BODY
        p2.font.size = Pt(6.5)
        p2.font.bold = True
        p2.font.color.rgb = TEXT_MUTED
        p2.space_after = Pt(4)

        p3 = tf.add_paragraph()
        p3.text = desc_st
        p3.font.name = FONT_BODY
        p3.font.size = Pt(7.5)
        p3.font.color.rgb = TEXT_SUB

        if idx < len(stages_a) - 1:
            cx = x_st + sub_w
            conn = s5.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, cx, sub_top + Inches(0.62), cx + sub_gap, sub_top + Inches(0.62))
            conn.line.color.rgb = col_pri
            conn.line.width = Pt(1.5)

    bot_top = Inches(2.7)
    bot_h = Inches(4.55)
    
    # Panel b (Left)
    b_left = Inches(0.5)
    b_w = Inches(3.85)
    p_b = s5.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, b_left, bot_top, b_w, bot_h)
    p_b.fill.solid()
    p_b.fill.fore_color.rgb = BG_WHITE
    p_b.line.color.rgb = BORDER_LIGHT
    p_b.line.width = Pt(1)

    tf_b = s5.shapes.add_textbox(b_left + Inches(0.12), bot_top + Inches(0.08), b_w - Inches(0.24), bot_h - Inches(0.16)).text_frame
    tf_b.word_wrap = True
    p = tf_b.paragraphs[0]
    p.text = "b  Deterministic Rule Engine (LipidExplorer)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(9.5)
    p.font.bold = True
    p.font.color.rgb = BLUE_PRI
    p.space_after = Pt(6)

    bullets_b = [
        ("XML Rule Asset", "libraryadd.xml: 517 rules, 20 adducts, 205 substituent groups, 10,089 product ions."),
        ("Numba JIT Kernel", "Precursor binary index in 10 ppm window; sub-ppm candidate filtering (99.65% recall in Top-20)."),
        ("Dynamic Chain Enum", "C & DB combinations (8 <= C <= 30; 0 <= DB <= 8), exact single-isotope formula."),
        ("3 MS/MS Roles", "1. Headgroup C0 (class diagnostic)\n2. Chain C1 (acyl diagnostic)\n3. Neutral Loss NL (cleavage mechanism)."),
        ("MS2 Peak Matching", "Continuous intensity scoring (ms2_match) + neutral lipid triacyl/diacyl closed scoring."),
        ("Ordinary CSA Pool", "Outputs candidate pool and baseline score b_C for every candidate in Ordinary CSA.")
    ]
    for k, v in bullets_b:
        p_k = tf_b.add_paragraph()
        p_k.text = k + ":"
        p_k.font.name = FONT_TITLE
        p_k.font.size = Pt(8)
        p_k.font.bold = True
        p_k.font.color.rgb = TEXT_MAIN
        
        p_v = tf_b.add_paragraph()
        p_v.text = v
        p_v.font.name = FONT_BODY
        p_v.font.size = Pt(7.2)
        p_v.font.color.rgb = TEXT_SUB
        p_v.space_after = Pt(3)

    # Panel c (Middle)
    c_left = Inches(4.5)
    c_w = Inches(4.15)
    p_c = s5.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, c_left, bot_top, c_w, bot_h)
    p_c.fill.solid()
    p_c.fill.fore_color.rgb = BG_WHITE
    p_c.line.color.rgb = BORDER_LIGHT
    p_c.line.width = Pt(1)

    tf_c = s5.shapes.add_textbox(c_left + Inches(0.12), bot_top + Inches(0.08), c_w - Inches(0.24), bot_h - Inches(0.16)).text_frame
    tf_c.word_wrap = True
    p = tf_c.paragraphs[0]
    p.text = "c  Relational GNN Reranker (graph/rerank)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(9.5)
    p.font.bold = True
    p.font.color.rgb = PURPLE_PRI
    p.space_after = Pt(6)

    bullets_c = [
        ("Candidate Graph", "4 node types: P (peaks), F (fragments), R (chemical chains), C (root) • 6 edge types (MATCH, RULE_PARENT, NEUTRAL_LOSS, USES_CHAIN, C-F, C-R)."),
        ("Zero Leakage", "Strict candidate-local isolation: Cross-candidate edges = 0. Natural shared-peak ambiguity."),
        ("Spectrum Transformer", "Permutation-equivariant Transformer without positional embedding: zS [128] & Hpeak [N, 128]."),
        ("3-Layer Relation GNN", "FiLM conditioning with zS + 4-head relational attention + Pre-LN FFN updating fragments HF."),
        ("Dual Attention Pool", "Branch 1: Target fragments h_C^F.\nBranch 2: Unexplained peaks z_unexp (captures 72% attention on 100% missing base peak)."),
        ("Candidate Fusion", "s_C = f(b_C) + λ·tanh(q_C - mean(q)) • Eliminates Frankenstein CSA score borrowing."),
        ("Annealed CSA Pool", "Train: Annealed LogSumExp (eliminates 80% gradient starvation) • Eval: HardMax S_H & winner.")
    ]
    for k, v in bullets_c:
        p_k = tf_c.add_paragraph()
        p_k.text = k + ":"
        p_k.font.name = FONT_TITLE
        p_k.font.size = Pt(8)
        p_k.font.bold = True
        p_k.font.color.rgb = TEXT_MAIN
        
        p_v = tf_c.add_paragraph()
        p_v.text = v
        p_v.font.name = FONT_BODY
        p_v.font.size = Pt(7.2)
        p_v.font.color.rgb = TEXT_SUB
        p_v.space_after = Pt(3)

    # Panel d (Right)
    d_left = Inches(8.8)
    d_w = Inches(4.033)
    p_d = s5.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, d_left, bot_top, d_w, bot_h)
    p_d.fill.solid()
    p_d.fill.fore_color.rgb = BG_WHITE
    p_d.line.color.rgb = BORDER_LIGHT
    p_d.line.width = Pt(1)

    tf_d = s5.shapes.add_textbox(d_left + Inches(0.12), bot_top + Inches(0.08), d_w - Inches(0.24), bot_h - Inches(0.16)).text_frame
    tf_d.word_wrap = True
    p = tf_d.paragraphs[0]
    p.text = "d  Universal Arbitrator (universal_arbitrator)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(9.5)
    p.font.bold = True
    p.font.color.rgb = AMBER_PRI
    p.space_after = Pt(6)

    bullets_d = [
        ("10 Specialist Clusters", "Covers all 534 classes (PC, PE, Acidic-PL, Cer, SM, TG, Glycolipid, FA, CAR, Sterols)."),
        ("Phase 1: Physical Dossier", "Headgroup proof, dual-chain mass balance closure, carboxylate anions, explained energy fraction."),
        ("Phase 2: Tier 1 Defense", "Tier 1 (both chains confirmed + mass balance closed) must NEVER be overthrown by Tier 3/4!"),
        ("Isobars Disambiguation", "Negative mode PE[-H]- vs PC[-CH3]- identical formula (0.0000 Da) headgroup court; PG vs BMP/LBPA."),
        ("Phase 3: Bayesian Score", "Continuous physical-Bayesian scoring combining headgroup, chains, mass balance, RT drift, adduct penalty."),
        ("LIPID MAPS 2020", "When sn-position cannot be distinguished by MS2, folds to Species Level: PC 34:1 (Grade B)."),
        ("Definitive Delivery", "Highest-confidence winner, co-ranked ties, Grade A-D, structured dossier for LipidAgent.")
    ]
    for k, v in bullets_d:
        p_k = tf_d.add_paragraph()
        p_k.text = k + ":"
        p_k.font.name = FONT_TITLE
        p_k.font.size = Pt(8)
        p_k.font.bold = True
        p_k.font.color.rgb = TEXT_MAIN
        
        p_v = tf_d.add_paragraph()
        p_v.text = v
        p_v.font.name = FONT_BODY
        p_v.font.size = Pt(7.2)
        p_v.font.color.rgb = TEXT_SUB
        p_v.space_after = Pt(3)

    prs.save(str(output_path))
    print(f"Successfully generated 5-Slide Nature Figure 1 PPTX at: {output_path}")

if __name__ == "__main__":
    pptx_path = OUTPUT_DIR / "figure1_nature_style.pptx"
    build_full_nature_pptx(pptx_path)
