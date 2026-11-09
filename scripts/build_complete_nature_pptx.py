#!/usr/bin/env python3
"""
Generate a complete, publication-grade multi-slide presentation for Nature Figure 1 and Subsystem Details:
- Slide 1: 全局全景主流程图 (Nature Fig. 1 Master Flowchart)
- Slide 2: 子系统细节一：LipidExplorer 科学计算与确定性规则引擎 (In-silico Cleavage & Rule Engine)
- Slide 3: 子系统细节二：Relational GNN 关系图神经网络重排与候选隔离 (Candidate-Local Graph & GNN Reranker)
- Slide 4: 子系统细节三：Universal Evidence Arbitrator 全域多阶段物理证据仲裁 (Constitutional Courts & Physical Dossier)
- Slide 5: 子系统细节四：LipidAgent 自主验证与不可伪造质谱证据镜像对齐 (Mirror Matching & Verifiable Claims)
"""

from pathlib import Path
import pptx
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN

OUTPUT_DIR = Path("/data1/xiahy/software")
ARTIFACT_DIR = Path("/data1/xiahy/.gemini/antigravity/brain/d86e58fa-148e-4991-b216-5a3f6832eff2")

# Palette Constants (Academic Nature / Editorial)
C_DARK = RGBColor(15, 23, 42)        # Slate 900
C_NAVY = RGBColor(30, 41, 59)        # Slate 800
C_BLUE = RGBColor(29, 78, 216)       # Blue 700
C_LIGHT_BLUE = RGBColor(239, 246, 255) # Blue 50
C_BORDER_BLUE = RGBColor(191, 219, 254) # Blue 200
C_GREEN = RGBColor(4, 120, 87)       # Emerald 700
C_LIGHT_GREEN = RGBColor(236, 253, 245) # Emerald 50
C_BORDER_GREEN = RGBColor(167, 243, 208)
C_PURPLE = RGBColor(124, 58, 237)    # Violet 600
C_LIGHT_PURPLE = RGBColor(245, 243, 255)
C_BORDER_PURPLE = RGBColor(221, 214, 254)
C_CORAL = RGBColor(220, 38, 38)      # Red 600
C_LIGHT_CORAL = RGBColor(254, 242, 242)
C_AMBER = RGBColor(217, 119, 6)      # Amber 600
C_LIGHT_AMBER = RGBColor(255, 251, 235)
C_BORDER_AMBER = RGBColor(253, 230, 138)
C_GRAY = RGBColor(100, 116, 139)     # Slate 500
C_LIGHT_GRAY = RGBColor(248, 250, 252) # Slate 50
C_BORDER_GRAY = RGBColor(226, 232, 240) # Slate 200
C_WHITE = RGBColor(255, 255, 255)

def create_header(slide, title_text, category_text):
    """Creates a standardized Nature-style header strip."""
    cat_box = slide.shapes.add_textbox(Inches(0.6), Inches(0.4), Inches(8), Inches(0.3))
    tf_cat = cat_box.text_frame
    tf_cat.word_wrap = True
    p_cat = tf_cat.paragraphs[0]
    p_cat.text = category_text.upper()
    p_cat.font.size = Pt(9)
    p_cat.font.bold = True
    p_cat.font.color.rgb = C_BLUE

    title_box = slide.shapes.add_textbox(Inches(0.6), Inches(0.65), Inches(12), Inches(0.5))
    tf_title = title_box.text_frame
    tf_title.word_wrap = True
    p_title = tf_title.paragraphs[0]
    p_title.text = title_text
    p_title.font.size = Pt(17)
    p_title.font.bold = True
    p_title.font.color.rgb = C_DARK

def add_card(slide, left, top, width, height, bg_color=C_WHITE, border_color=C_BORDER_GRAY):
    """Creates a rounded rectangle card."""
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    card.fill.solid()
    card.fill.fore_color.rgb = bg_color
    if border_color:
        card.line.color.rgb = border_color
        card.line.width = Pt(1)
    else:
        card.line.fill.background()
    return card

def add_flow_arrow(slide, start_x, start_y, end_x, end_y, color=C_GRAY):
    """Draws a directed connector arrow."""
    connector = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, start_x, start_y, end_x, end_y)
    connector.line.color.rgb = color
    connector.line.width = Pt(1.5)
    return connector

def build_presentation():
    prs = pptx.Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5) # 16:9 Widescreen Standard
    blank_layout = prs.slide_layouts[6]

    # =========================================================================
    # SLIDE 1: Master Overview (Nature Fig. 1 Global Panoroma)
    # =========================================================================
    slide1 = prs.slides.add_slide(blank_layout)
    create_header(slide1, "Fig. 1 | 全局全景主流程图 (LipidExplorer ➜ GNN ➜ Arbitrator ➜ LipidAgent)", "Figure 1: Master Overview")
    
    # Left pipeline indicator card
    add_card(slide1, Inches(0.6), Inches(1.3), Inches(3.6), Inches(5.8), C_LIGHT_GRAY, C_BORDER_GRAY)
    
    tb = slide1.shapes.add_textbox(Inches(0.8), Inches(1.45), Inches(3.2), Inches(0.4))
    p = tb.text_frame.paragraphs[0]
    p.text = "FOUR-STAGE PROGRESSION"
    p.font.size = Pt(9)
    p.font.bold = True
    p.font.color.rgb = C_DARK

    stages = [
        ("1", "Raw LC-MS/MS & Centroid Index", "mzML DDA/DIA, ±10 ppm Precursor Kernel", C_DARK, C_LIGHT_GRAY, C_BORDER_GRAY),
        ("2", "LipidExplorer Deterministic Engine", "517 XML rules, combinatorial chains, baseline b_C", C_BLUE, C_LIGHT_BLUE, C_BORDER_BLUE),
        ("3", "Relational GNN Candidate Reranker", "Candidate-local graph, FiLM modulation, dual pool", C_PURPLE, C_LIGHT_PURPLE, C_BORDER_PURPLE),
        ("4", "Universal Arbitrator & LipidAgent", "10 tool clusters, Tier 1 court, mirror verification", C_GREEN, C_LIGHT_GREEN, C_BORDER_GREEN),
    ]

    for i, (badge, title, desc, col, bg_col, bdr_col) in enumerate(stages):
        y = Inches(1.95 + i * 1.25)
        card = add_card(slide1, Inches(0.8), y, Inches(3.2), Inches(1.05), bg_col, bdr_col)
        
        # Badge
        b_shape = slide1.shapes.add_shape(MSO_SHAPE.OVAL, Inches(0.95), y + Inches(0.15), Inches(0.3), Inches(0.3))
        b_shape.fill.solid()
        b_shape.fill.fore_color.rgb = col
        b_shape.line.fill.background()
        tf = b_shape.text_frame
        p = tf.paragraphs[0]
        p.text = badge
        p.font.size = Pt(10)
        p.font.bold = True
        p.font.color.rgb = C_WHITE
        p.alignment = PP_ALIGN.CENTER

        # Texts
        tb = slide1.shapes.add_textbox(Inches(1.35), y + Inches(0.1), Inches(2.5), Inches(0.8))
        tf = tb.text_frame
        tf.word_wrap = True
        p1 = tf.paragraphs[0]
        p1.text = title
        p1.font.size = Pt(10)
        p1.font.bold = True
        p1.font.color.rgb = col

        p2 = tf.add_paragraph()
        p2.text = desc
        p2.font.size = Pt(7.8)
        p2.font.color.rgb = C_NAVY

        if i < 3:
            add_flow_arrow(slide1, Inches(2.4), y + Inches(1.05), Inches(2.4), y + Inches(1.25), C_GRAY)

    # Right Side: Embed the master publication high-res rendering
    png_path = OUTPUT_DIR / "figure1_nature_style.png"
    if png_path.exists():
        slide1.shapes.add_picture(str(png_path), Inches(4.4), Inches(1.3), height=Inches(5.8))

    # =========================================================================
    # SLIDE 2: Subsystem 1: LipidExplorer Rule Engine
    # =========================================================================
    slide2 = prs.slides.add_slide(blank_layout)
    create_header(slide2, "子系统细节一：LipidExplorer 科学计算与确定性规则引擎", "Subsystem Details: Stage 1")

    # 3 Flow Columns
    cols_s2 = [
        ("Step 1: 亚 ppm 质量索引核", "Numba JIT 加速与前体极速粗筛", [
            ("前体精准匹配", "Precursor m/z 760.5851 ± 10 ppm 搜索窗口"),
            ("二分查找加速", "candidate_index_kernel.py: O(log N) 耗时 < 0.2 ms"),
            ("全谱加合物覆盖", "支持 [M+H]+, [M+Na]+, [M+NH4]+, [M-H]-, [M+FA-H]- 等 20 种"),
            ("极性隔离机制", "正负离子模式严格物理隔离，消除假阳性候选")
        ], C_BLUE, C_LIGHT_BLUE, C_BORDER_BLUE),
        ("Step 2: 动态酰基链组合学", "chain_enum.py 严格质守恒组合遍历", [
            ("空间约束定义", "碳数 8 ≤ C ≤ 30，双键数 0 ≤ DB ≤ 8"),
            ("位置排列组合", "sn-1 / sn-2 异构体完全二元配对 (如 16:0_18:1 vs 18:0_16:1)"),
            ("非天然链剪枝", "智能修剪奇数碳链与超饱和非生理学极端候选"),
            ("闭合质量守恒", "Σ(Chain mass) + Backbone + Adduct = Precursor")
        ], C_PURPLE, C_LIGHT_PURPLE, C_BORDER_PURPLE),
        ("Step 3: 517 XML 规则切分与评分", "libraryadd.xml 与连续基线打分 b_C", [
            ("特征碎片规则", "517 条 XML 精细断裂规则，涵盖 205 类取代基团"),
            ("多重碎片归因", "头基诊断峰 (184.07)、酰基羧酸根 ([RCOO]-)、中性丢失 (NL)"),
            ("连续基线公式", "b_C = w_class · S_class + w_chain · S_chain + w_NL · S_NL"),
            ("普通候选证据池", "输出 Top-K 候选脂质与匹配碎片，杜绝科学幻觉")
        ], C_GREEN, C_LIGHT_GREEN, C_BORDER_GREEN),
    ]

    for i, (stitle, ssub, items, col, bg_col, bdr_col) in enumerate(cols_s2):
        x = Inches(0.6 + i * 4.15)
        add_card(slide2, x, Inches(1.3), Inches(3.85), Inches(5.8), C_WHITE, bdr_col)
        
        # Header strip inside card
        header_shape = slide2.shapes.add_shape(MSO_SHAPE.RECTANGLE, x, Inches(1.3), Inches(3.85), Inches(0.85))
        header_shape.fill.solid()
        header_shape.fill.fore_color.rgb = bg_col
        header_shape.line.fill.background()
        
        tb = slide2.shapes.add_textbox(x + Inches(0.15), Inches(1.35), Inches(3.55), Inches(0.75))
        tf = tb.text_frame
        tf.word_wrap = True
        p1 = tf.paragraphs[0]
        p1.text = stitle
        p1.font.size = Pt(11)
        p1.font.bold = True
        p1.font.color.rgb = col
        p2 = tf.add_paragraph()
        p2.text = ssub
        p2.font.size = Pt(8)
        p2.font.color.rgb = C_GRAY

        # Content bullets
        for j, (it_title, it_desc) in enumerate(items):
            y_box = Inches(2.35 + j * 1.12)
            add_card(slide2, x + Inches(0.15), y_box, Inches(3.55), Inches(0.98), C_LIGHT_GRAY, C_BORDER_GRAY)
            tb_item = slide2.shapes.add_textbox(x + Inches(0.2), y_box + Inches(0.08), Inches(3.45), Inches(0.8))
            tf_item = tb_item.text_frame
            tf_item.word_wrap = True
            p_t = tf_item.paragraphs[0]
            p_t.text = it_title
            p_t.font.size = Pt(9.5)
            p_t.font.bold = True
            p_t.font.color.rgb = C_DARK
            p_d = tf_item.add_paragraph()
            p_d.text = it_desc
            p_d.font.size = Pt(8)
            p_d.font.color.rgb = C_NAVY

        if i < 2:
            add_flow_arrow(slide2, x + Inches(3.85), Inches(4.0), x + Inches(4.15), Inches(4.0), C_GRAY)

    # =========================================================================
    # SLIDE 3: Subsystem 2: Relational GNN Reranker
    # =========================================================================
    slide3 = prs.slides.add_slide(blank_layout)
    create_header(slide3, "子系统细节二：Relational GNN 深度重排图构建与模型架构", "Subsystem Details: Stage 1.5")

    cols_s3 = [
        ("Step 1: 零泄漏候选局部图构建", "CandidateLocalGraph 严格物理拓扑隔离", [
            ("4 大异构节点类型", "P (前体节点), F (匹配碎片峰), R (断裂规则), C (候选分子)"),
            ("6 种定向物理边", "REL_MATCH, REL_RULE_PARENT, REL_USES_CHAIN, C-F, C-R, P-C"),
            ("严格零泄漏隔离", "每个候选构建独立子图，杜绝跨分子特征偷窥与交叉污染"),
            ("连续高精度质量嵌入", "质荷比高维正弦频率编码，精确保留 sub-Da 质量差")
        ], C_BLUE, C_LIGHT_BLUE, C_BORDER_BLUE),
        ("Step 2: 质谱 Transformer 与 FiLM 调制", "NativeSpectrumEncoder & FiLM Relational GNN", [
            ("全谱全局编码器", "NativeSpectrumEncoder 提取全局谱图嵌入 z_S ∈ ℝ¹²⁸ 及峰特征"),
            ("FiLM 特征调制公式", "h̃ = (1 + 0.1 · tanh(γ(z_S))) ⊙ LN(h) + β(z_S)"),
            ("全局与化学先验融合", "根据全谱离子分布动态缩放与偏置局部化学图节点"),
            ("4 头关系注意力机制", "在 P-C, C-R, R-F, F-P 边类型上计算多粒度图注意力权重")
        ], C_PURPLE, C_LIGHT_PURPLE, C_BORDER_PURPLE),
        ("Step 3: 双路池化与残差融合", "pool_and_fuse.py 与嵌合峰惩罚机制", [
            ("解释碎片注意力池化", "FragmentAttentionPooling 提取解释能量: h_C^F = Σ α_i h_fi^F"),
            ("未解释谱图惩罚池", "UnexplainedSpectrumPool 抑制高丰度嵌合峰 (72% 权重聚焦杂峰)"),
            ("单调残差融合打分", "s_C = f(b_C) + λ · tanh(q_C - q̄)，确保深度学习不推翻客观事实"),
            ("退火 LogSumExp 决策", "S_H = τ · log Σ exp(s_C / τ)，自适应 HardMax 选取优胜分子")
        ], C_CORAL, C_LIGHT_CORAL, RGBColor(254, 202, 202)),
    ]

    for i, (stitle, ssub, items, col, bg_col, bdr_col) in enumerate(cols_s3):
        x = Inches(0.6 + i * 4.15)
        add_card(slide3, x, Inches(1.3), Inches(3.85), Inches(5.8), C_WHITE, bdr_col)
        
        header_shape = slide3.shapes.add_shape(MSO_SHAPE.RECTANGLE, x, Inches(1.3), Inches(3.85), Inches(0.85))
        header_shape.fill.solid()
        header_shape.fill.fore_color.rgb = bg_col
        header_shape.line.fill.background()
        
        tb = slide3.shapes.add_textbox(x + Inches(0.15), Inches(1.35), Inches(3.55), Inches(0.75))
        tf = tb.text_frame
        tf.word_wrap = True
        p1 = tf.paragraphs[0]
        p1.text = stitle
        p1.font.size = Pt(11)
        p1.font.bold = True
        p1.font.color.rgb = col
        p2 = tf.add_paragraph()
        p2.text = ssub
        p2.font.size = Pt(8)
        p2.font.color.rgb = C_GRAY

        for j, (it_title, it_desc) in enumerate(items):
            y_box = Inches(2.35 + j * 1.12)
            add_card(slide3, x + Inches(0.15), y_box, Inches(3.55), Inches(0.98), C_LIGHT_GRAY, C_BORDER_GRAY)
            tb_item = slide3.shapes.add_textbox(x + Inches(0.2), y_box + Inches(0.08), Inches(3.45), Inches(0.8))
            tf_item = tb_item.text_frame
            tf_item.word_wrap = True
            p_t = tf_item.paragraphs[0]
            p_t.text = it_title
            p_t.font.size = Pt(9.5)
            p_t.font.bold = True
            p_t.font.color.rgb = C_DARK
            p_d = tf_item.add_paragraph()
            p_d.text = it_desc
            p_d.font.size = Pt(8)
            p_d.font.color.rgb = C_NAVY

        if i < 2:
            add_flow_arrow(slide3, x + Inches(3.85), Inches(4.0), x + Inches(4.15), Inches(4.0), C_GRAY)

    # =========================================================================
    # SLIDE 4: Subsystem 3: Universal Evidence Arbitrator
    # =========================================================================
    slide4 = prs.slides.add_slide(blank_layout)
    create_header(slide4, "子系统细节三：Universal Evidence Arbitrator 全域多阶段物理证据仲裁", "Subsystem Details: Stage 2")

    cols_s4 = [
        ("Step 1: 10 大专家工具集群", "全谱系脂质专属证据链构建", [
            ("甘油磷脂专家集群", "Choline (PC/SM), Ethanolamine (PE), Acidic (PI/PS/PG/PA)"),
            ("中性与鞘脂专家集群", "Neutral Glycerol (TG/DG), Ceramide, Complex Sphingo (HexCer)"),
            ("脂肪酸与固醇集群", "FA & Oxylipin, Sterol (CE/胆汁酸), Conjugated (AcylCarn/CoQ)"),
            ("四大物理证据支柱", "头基诊断峰、双链羧酸根、闭合质量守恒 (Δm < 5 ppm)、碰撞能量动态")
        ], C_BLUE, C_LIGHT_BLUE, C_BORDER_BLUE),
        ("Step 2: 宪法级仲裁法庭规则", "Constitutional Rules 杜绝假阳性推翻", [
            ("宪法第一铁律 (Tier 1)", "双链均有明确 [RCOO]- 且闭合质量守恒者，不可被纯数学打分推翻"),
            ("0.0000 Da 同量异位素法庭", "PE [M-H]- vs PC [M-CH3]- 严格通过 m/z 140.012 与 168.043 头基决断"),
            ("同分异构体去伪存真", "结合保留时间 RT 趋势模型与特征重排碎片区分 DCA vs CDCA"),
            ("严格命名降级保护", "sn-1/sn-2 强度比值未达 2.5 阈值时，自动折叠回 PC 34:1 保护命名")
        ], C_AMBER, C_LIGHT_AMBER, C_BORDER_AMBER),
        ("Step 3: 连续贝叶斯打分与置信分级", "物理可信度量化与 Grade A-D 交付", [
            ("连续后验概率模型", "P(Cand|MS2) = σ(w_phys · E_phys + w_GNN · s_C - Penalty_isobar)"),
            ("Grade A (极高置信度)", "双侧链断裂确证 + 头基吻合 + 质量守恒闭合 (Δm < 2 ppm)"),
            ("Grade B / C (中高置信度)", "单侧链确证或仅头基确证，严格折叠为分子物种级或类别级"),
            ("Grade D (拒绝排除)", "质量亏损过大或严重违反电荷极性特征，强制剔除假阳性")
        ], C_GREEN, C_LIGHT_GREEN, C_BORDER_GREEN),
    ]

    for i, (stitle, ssub, items, col, bg_col, bdr_col) in enumerate(cols_s4):
        x = Inches(0.6 + i * 4.15)
        add_card(slide4, x, Inches(1.3), Inches(3.85), Inches(5.8), C_WHITE, bdr_col)
        
        header_shape = slide4.shapes.add_shape(MSO_SHAPE.RECTANGLE, x, Inches(1.3), Inches(3.85), Inches(0.85))
        header_shape.fill.solid()
        header_shape.fill.fore_color.rgb = bg_col
        header_shape.line.fill.background()
        
        tb = slide4.shapes.add_textbox(x + Inches(0.15), Inches(1.35), Inches(3.55), Inches(0.75))
        tf = tb.text_frame
        tf.word_wrap = True
        p1 = tf.paragraphs[0]
        p1.text = stitle
        p1.font.size = Pt(11)
        p1.font.bold = True
        p1.font.color.rgb = col
        p2 = tf.add_paragraph()
        p2.text = ssub
        p2.font.size = Pt(8)
        p2.font.color.rgb = C_GRAY

        for j, (it_title, it_desc) in enumerate(items):
            y_box = Inches(2.35 + j * 1.12)
            add_card(slide4, x + Inches(0.15), y_box, Inches(3.55), Inches(0.98), C_LIGHT_GRAY, C_BORDER_GRAY)
            tb_item = slide4.shapes.add_textbox(x + Inches(0.2), y_box + Inches(0.08), Inches(3.45), Inches(0.8))
            tf_item = tb_item.text_frame
            tf_item.word_wrap = True
            p_t = tf_item.paragraphs[0]
            p_t.text = it_title
            p_t.font.size = Pt(9.5)
            p_t.font.bold = True
            p_t.font.color.rgb = C_DARK
            p_d = tf_item.add_paragraph()
            p_d.text = it_desc
            p_d.font.size = Pt(8)
            p_d.font.color.rgb = C_NAVY

        if i < 2:
            add_flow_arrow(slide4, x + Inches(3.85), Inches(4.0), x + Inches(4.15), Inches(4.0), C_GRAY)

    # =========================================================================
    # SLIDE 5: Subsystem 4: LipidAgent Autonomous Verification
    # =========================================================================
    slide5 = prs.slides.add_slide(blank_layout)
    create_header(slide5, "子系统细节四：LipidAgent 自主验证与不可伪造质谱证据镜像对齐", "Subsystem Details: Stage 3")

    cols_s5 = [
        ("Step 1: 确定性镜像质谱对齐", "Mirror Plot 对比实验谱与理论断裂", [
            ("上下镜像对称投影", "上层显示实验实测 MS2 谱图，下层显示理论计算在库碎片"),
            ("对齐连线精准匹配", "绿色垂直虚线高亮匹配特征碎片，直观展现质荷比吻合度"),
            ("未解释背景识别", "清晰展示未匹配背景杂峰，为嵌合峰评估提供直观视觉支撑"),
            ("多碰撞能量融合", "支持低中高 CE 多能级镜像叠加，展现断裂动力学行为")
        ], C_BLUE, C_LIGHT_BLUE, C_BORDER_BLUE),
        ("Step 2: 不可伪造事实声明追踪", "Verifiable Claims & Evidence Provenance", [
            ("结构声明严谨溯源", "记录每一条鉴定结论所依据的具体 m/z、强度与理论规则 ID"),
            ("杜绝大模型幻觉", "所有科学结论均绑定在不可篡改的底层物理质谱数据上"),
            ("全链路审计日志", "记录从规则引擎筛选、GNN 重排到仲裁法庭裁决的完整决策链"),
            ("跨平台标准化导出", "输出标准化 JSON / CSV，无缝对接下游代谢通路分析")
        ], C_PURPLE, C_LIGHT_PURPLE, C_BORDER_PURPLE),
        ("Step 3: 智能体生态与服务交互", "MCP 协议与自动化报告交付", [
            ("Model Context Protocol", "原生支持 MCP 标准工具接口，供大语言模型自主调阅质谱证据"),
            ("多轮交互式排查", "科学家可通过自然语言向 Agent 质询特定同分异构体的排除原因"),
            ("高内聚 FastAPI 接口", "提供企业级 REST API，支持与自动化质谱仪工作站直接集成"),
            ("最终 Grade A 报告交付", "自动生成包含镜像图、置信等级与命名规范的 PDF/HTML 报告")
        ], C_GREEN, C_LIGHT_GREEN, C_BORDER_GREEN),
    ]

    for i, (stitle, ssub, items, col, bg_col, bdr_col) in enumerate(cols_s5):
        x = Inches(0.6 + i * 4.15)
        add_card(slide5, x, Inches(1.3), Inches(3.85), Inches(5.8), C_WHITE, bdr_col)
        
        header_shape = slide5.shapes.add_shape(MSO_SHAPE.RECTANGLE, x, Inches(1.3), Inches(3.85), Inches(0.85))
        header_shape.fill.solid()
        header_shape.fill.fore_color.rgb = bg_col
        header_shape.line.fill.background()
        
        tb = slide5.shapes.add_textbox(x + Inches(0.15), Inches(1.35), Inches(3.55), Inches(0.75))
        tf = tb.text_frame
        tf.word_wrap = True
        p1 = tf.paragraphs[0]
        p1.text = stitle
        p1.font.size = Pt(11)
        p1.font.bold = True
        p1.font.color.rgb = col
        p2 = tf.add_paragraph()
        p2.text = ssub
        p2.font.size = Pt(8)
        p2.font.color.rgb = C_GRAY

        for j, (it_title, it_desc) in enumerate(items):
            y_box = Inches(2.35 + j * 1.12)
            add_card(slide5, x + Inches(0.15), y_box, Inches(3.55), Inches(0.98), C_LIGHT_GRAY, C_BORDER_GRAY)
            tb_item = slide5.shapes.add_textbox(x + Inches(0.2), y_box + Inches(0.08), Inches(3.45), Inches(0.8))
            tf_item = tb_item.text_frame
            tf_item.word_wrap = True
            p_t = tf_item.paragraphs[0]
            p_t.text = it_title
            p_t.font.size = Pt(9.5)
            p_t.font.bold = True
            p_t.font.color.rgb = C_DARK
            p_d = tf_item.add_paragraph()
            p_d.text = it_desc
            p_d.font.size = Pt(8)
            p_d.font.color.rgb = C_NAVY

        if i < 2:
            add_flow_arrow(slide5, x + Inches(3.85), Inches(4.0), x + Inches(4.15), Inches(4.0), C_GRAY)

    # Save presentation to both paths
    pptx_soft = OUTPUT_DIR / "figure1_nature_style.pptx"
    pptx_art = ARTIFACT_DIR / "figure1_nature_style.pptx"
    prs.save(str(pptx_soft))
    prs.save(str(pptx_art))
    print(f"Saved complete 5-slide PPTX to {pptx_soft} and {pptx_art}")

if __name__ == "__main__":
    build_presentation()
