#!/usr/bin/env python3
"""
Generate a professional, fully-editable PowerPoint presentation for the
LipidExplorer Candidate Relation Reranker project.

All shapes, arrows, cards, text frames, and badges are native vector shapes
(DrawingML) in PowerPoint, meaning they can be ungrouped, edited, resized,
and restyled directly in Microsoft PowerPoint or WPS Office.
"""

from pathlib import Path
import pptx
from pptx.util import Inches, Pt
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR

# -----------------------------------------------------------------------------
# Color Palette Constants
# -----------------------------------------------------------------------------
BG_DARK = RGBColor(15, 23, 42)        # Slate 900
HEADER_DARK = RGBColor(30, 41, 59)    # Slate 800
TEXT_WHITE = RGBColor(255, 255, 255)
TEXT_MUTED = RGBColor(148, 163, 184)  # Slate 400
TEXT_DARK = RGBColor(30, 41, 59)      # Slate 800
TEXT_BODY = RGBColor(71, 85, 105)     # Slate 600

# Functional Accent Colors
COLOR_BLUE = RGBColor(37, 99, 235)     # Blue 600 (Spectrum Encoder)
COLOR_BLUE_LIGHT = RGBColor(239, 246, 255) # Blue 50
COLOR_BLUE_BORDER = RGBColor(147, 197, 253)

COLOR_GREEN = RGBColor(16, 185, 129)   # Emerald 500 (Fragments & Graph)
COLOR_GREEN_LIGHT = RGBColor(236, 253, 245) # Emerald 50
COLOR_GREEN_BORDER = RGBColor(110, 231, 183)

COLOR_PURPLE = RGBColor(124, 58, 237)  # Violet 600 (Relation GNN)
COLOR_PURPLE_LIGHT = RGBColor(245, 243, 255) # Violet 50
COLOR_PURPLE_BORDER = RGBColor(196, 181, 253)

COLOR_AMBER = RGBColor(217, 119, 6)    # Amber 600 (Pooling & Baseline)
COLOR_AMBER_LIGHT = RGBColor(254, 243, 199) # Amber 50
COLOR_AMBER_BORDER = RGBColor(252, 211, 77)

COLOR_ROSE = RGBColor(225, 29, 72)     # Rose 600 (Fusion & Scores)
COLOR_ROSE_LIGHT = RGBColor(255, 241, 242) # Rose 50
COLOR_ROSE_BORDER = RGBColor(253, 164, 175)

COLOR_CARD_BG = RGBColor(248, 250, 252) # Slate 50
COLOR_CARD_BORDER = RGBColor(226, 232, 240) # Slate 200

FONT_TITLE = "Microsoft YaHei"
FONT_BODY = "Microsoft YaHei"
FONT_CODE = "Consolas"

# -----------------------------------------------------------------------------
# Helper Functions
# -----------------------------------------------------------------------------
def set_shape_flat(shape, fill_color, border_color=None, border_width=1):
    shape.fill.solid()
    shape.fill.fore_color.rgb = fill_color
    if border_color:
        shape.line.color.rgb = border_color
        shape.line.width = Pt(border_width)
    else:
        shape.line.fill.background()

def add_header(slide, title_text, category_text="LIPIDEXPLORER RERANK ARCHITECTURE"):
    # Header bar container
    header_box = slide.shapes.add_textbox(Inches(0.8), Inches(0.4), Inches(11.733), Inches(0.9))
    tf = header_box.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0
    
    # Category / Tag
    p0 = tf.paragraphs[0]
    p0.text = category_text.upper()
    p0.font.name = FONT_BODY
    p0.font.size = Pt(10)
    p0.font.bold = True
    p0.font.color.rgb = COLOR_BLUE
    p0.space_after = Pt(2)
    
    # Title
    p1 = tf.add_paragraph()
    p1.text = title_text
    p1.font.name = FONT_TITLE
    p1.font.size = Pt(20)
    p1.font.bold = True
    p1.font.color.rgb = TEXT_DARK

def add_badge(slide, left, top, width, height, text, bg_color, text_color):
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    set_shape_flat(shape, bg_color, None)
    shape.text_frame.margin_left = shape.text_frame.margin_right = Inches(0.05)
    shape.text_frame.margin_top = shape.text_frame.margin_bottom = Inches(0.02)
    p = shape.text_frame.paragraphs[0]
    p.text = text
    p.alignment = PP_ALIGN.CENTER
    p.font.name = FONT_BODY
    p.font.size = Pt(9)
    p.font.bold = True
    p.font.color.rgb = text_color
    return shape

def add_bullet_point(tf, bold_prefix, text_content, font_size=11, space_after=6):
    p = tf.add_paragraph()
    p.font.size = Pt(font_size)
    p.font.name = FONT_BODY
    p.space_after = Pt(space_after)
    
    run_bold = p.add_run()
    run_bold.text = bold_prefix + " "
    run_bold.font.bold = True
    run_bold.font.color.rgb = TEXT_DARK
    
    run_body = p.add_run()
    run_body.text = text_content
    run_body.font.color.rgb = TEXT_BODY

def add_connector_arrow(slide, start_left, start_top, end_left, end_top, color=COLOR_BLUE):
    connector = slide.shapes.add_connector(
        MSO_CONNECTOR.STRAIGHT, start_left, start_top, end_left, end_top
    )
    connector.line.color.rgb = color
    connector.line.width = Pt(1.5)
    return connector

# -----------------------------------------------------------------------------
# Main Slide Generation
# -----------------------------------------------------------------------------
def build_presentation(output_path: Path):
    prs = pptx.Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank_layout = prs.slide_layouts[6]

    # =========================================================================
    # SLIDE 1: Title & 3-Layer System Positioning
    # =========================================================================
    slide1 = prs.slides.add_slide(blank_layout)
    
    # Top banner background (dark)
    top_banner = slide1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(2.2))
    set_shape_flat(top_banner, BG_DARK, None)
    
    title_box = slide1.shapes.add_textbox(Inches(0.8), Inches(0.4), Inches(11.733), Inches(1.4))
    tf = title_box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = "脂质串联质谱重排系统 (Candidate Relation Reranker)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(26)
    p.font.bold = True
    p.font.color.rgb = TEXT_WHITE
    p.space_after = Pt(6)
    
    p2 = tf.add_paragraph()
    p2.text = "科学计算规则引擎 (LipidExplorer) ➜ 结构化证据合同 (Evidence) ➜ 异构图神经重排模型 (Relation Reranker)"
    p2.font.name = FONT_BODY
    p2.font.size = Pt(13)
    p2.font.color.rgb = TEXT_MUTED

    # 3 Architecture Pillars (Cards)
    card_w = Inches(3.64)
    card_h = Inches(4.7)
    card_top = Inches(2.5)

    # Column 1: LipidExplorer
    left1 = Inches(0.8)
    c1 = slide1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left1, card_top, card_w, card_h)
    set_shape_flat(c1, COLOR_CARD_BG, COLOR_BLUE_BORDER, 1.5)
    add_badge(slide1, left1 + Inches(0.2), card_top + Inches(0.2), Inches(1.4), Inches(0.3), "科学计算引擎", COLOR_BLUE, TEXT_WHITE)
    
    tf1 = slide1.shapes.add_textbox(left1 + Inches(0.2), card_top + Inches(0.6), card_w - Inches(0.4), card_h - Inches(0.8)).text_frame
    tf1.word_wrap = True
    p = tf1.paragraphs[0]
    p.text = "LipidExplorer 规则引擎"
    p.font.name = FONT_TITLE
    p.font.size = Pt(16)
    p.font.bold = True
    p.font.color.rgb = TEXT_DARK
    p.space_after = Pt(10)
    add_bullet_point(tf1, "角色定位:", "基于权威化学规则库，完成前体约束、链枚举与确定性理论碎片匹配。")
    add_bullet_point(tf1, "输入项:", "① libraryadd.xml 规则库 (517规则, 20加合物)\n② 实测 MS2 (前体 m/z, 极性, 峰表 [m/z, 强度])\n③ 实验参数 (容差 10 ppm, 分类预算 30)")
    add_bullet_point(tf1, "核心计算:", "化学式公式解析、取代基组合、理论离子生成、峰匹配、诊断峰与规则打分。")
    add_bullet_point(tf1, "输出项:", "候选池清单 (Ordinary CSA)、规则基线得分 b_H、实测与理论匹配证据。")

    # Column 2: Evidence Layer
    left2 = left1 + card_w + Inches(0.4)
    c2 = slide1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left2, card_top, card_w, card_h)
    set_shape_flat(c2, COLOR_CARD_BG, COLOR_GREEN_BORDER, 1.5)
    add_badge(slide2 := slide1, left2 + Inches(0.2), card_top + Inches(0.2), Inches(1.4), Inches(0.3), "数据与图证据合同", COLOR_GREEN, TEXT_WHITE)
    
    tf2 = slide1.shapes.add_textbox(left2 + Inches(0.2), card_top + Inches(0.6), card_w - Inches(0.4), card_h - Inches(0.8)).text_frame
    tf2.word_wrap = True
    p = tf2.paragraphs[0]
    p.text = "Graph Evidence 协议"
    p.font.name = FONT_TITLE
    p.font.size = Pt(16)
    p.font.bold = True
    p.font.color.rgb = TEXT_DARK
    p.space_after = Pt(10)
    add_bullet_point(tf2, "角色定位:", "隔离科学计算与神经网络，将引擎结果结构化为可追溯局部异构图。")
    add_bullet_point(tf2, "输入项:", "LipidExplorer 鉴定输出 + 谱图元数据 (无真值 Ground-Truth 注入)。")
    add_bullet_point(tf2, "核心处理:", "① 确定性 UID 散列 (cand_uid, frag_uid, peak_uid)\n② 拓扑关系提取 (Parent, Match, Chain)\n③ 峰索引映射与规范化缓存校验。")
    add_bullet_point(tf2, "输出项:", "EvidenceSnapshot 结构体 / Parquet:\n- P (实测峰), F (理论碎片), R (链变量)\n- 6类有向边属性 (ppm, Δm, chain_type)")

    # Column 3: Relation Reranker
    left3 = left2 + card_w + Inches(0.4)
    c3 = slide1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left3, card_top, card_w, card_h)
    set_shape_flat(c3, COLOR_CARD_BG, COLOR_PURPLE_BORDER, 1.5)
    add_badge(slide1, left3 + Inches(0.2), card_top + Inches(0.2), Inches(1.4), Inches(0.3), "深度关系重排", COLOR_PURPLE, TEXT_WHITE)
    
    tf3 = slide1.shapes.add_textbox(left3 + Inches(0.2), card_top + Inches(0.6), card_w - Inches(0.4), card_h - Inches(0.8)).text_frame
    tf3.word_wrap = True
    p = tf3.paragraphs[0]
    p.text = "CandidateRelationReranker"
    p.font.name = FONT_TITLE
    p.font.size = Pt(16)
    p.font.bold = True
    p.font.color.rgb = TEXT_DARK
    p.space_after = Pt(10)
    add_bullet_point(tf3, "角色定位:", "在规则引擎生成的候选空间内，利用图神经网络学习精细化排序。")
    add_bullet_point(tf3, "输入项:", "全谱张量 [B, N] + 候选局部图批次 + 规则基线分数向量 b_H [num_csas]。")
    add_bullet_point(tf3, "核心计算:", "① Native 谱图编码器 (2层 Transformer)\n② 谱图调制 3层 Relation GNN (FiLM)\n③ 碎片注意力池化 + CSA HardMax\n④ 均值中心化与有界残差晚期融合。")
    add_bullet_point(tf3, "输出项:", "CSA 融合最终得分 s_H、胜出候选 UID、有界残差 r_H 与 Listwise 排序。")

    # Connectors between cards
    add_connector_arrow(slide1, left1 + card_w, card_top + Inches(2.3), left2, card_top + Inches(2.3), COLOR_BLUE)
    add_connector_arrow(slide1, left2 + card_w, card_top + Inches(2.3), left3, card_top + Inches(2.3), COLOR_GREEN)


    # =========================================================================
    # SLIDE 2: End-to-End Pipeline & Tensor Flow
    # =========================================================================
    slide2 = prs.slides.add_slide(blank_layout)
    add_header(slide2, "端到端深度重排模型数据流与张量传递 (End-to-End Tensor Flow)", "MODEL ARCHITECTURE")
    
    # 6 Sequential Pipeline Steps (Cards across slide)
    steps = [
        {
            "num": "01", "name": "谱图编码器\nSpectrumEncoder", "color": COLOR_BLUE, "bg": COLOR_BLUE_LIGHT, "border": COLOR_BLUE_BORDER,
            "in": "实测谱图 (前体 m/z,\n极性, 峰 m/z, 强度, mask)",
            "shape_in": "[B], [B, N]",
            "calc": "Mass Fourier (64D)\nDelta Fourier (32D)\nIntensity MLP (16D)\n2-Layer Transformer",
            "out": "全谱向量 zS\n逐峰向量 Hpeak",
            "shape_out": "[B, 128]\n[B, N, 128]"
        },
        {
            "num": "02", "name": "局部异构图构建\nCandidateLocalGraph", "color": COLOR_GREEN, "bg": COLOR_GREEN_LIGHT, "border": COLOR_GREEN_BORDER,
            "in": "Hpeak + 理论碎片\n(m/z, Δm, charge)\n+ 脂肪酸链变量",
            "shape_in": "EvidenceSnapshot",
            "calc": "P节点: Hpeak切片\nF节点: FragmentEnc\nR节点: ChainToken\n6类有向边投影编码",
            "out": "候选节点张量 node_x\n边特征张量 edge_emb",
            "shape_out": "[N_total, 128]\n[E_total, 32]"
        },
        {
            "num": "03", "name": "谱图调制关系GNN\nRelationGNN (3层)", "color": COLOR_PURPLE, "bg": COLOR_PURPLE_LIGHT, "border": COLOR_PURPLE_BORDER,
            "in": "node_x [N, 128]\nedge_emb [E, 32]\nzS [G, 128]",
            "shape_in": "局部无泄漏图",
            "calc": "① FiLM 全谱条件调制\n② 6关系多头自注意力\n③ Pre-LN + FFN残差\n多轮消息汇聚更新",
            "out": "更新后节点表征 H\n理论碎片表征 HF",
            "shape_out": "[N_total, 128]\n[N_f, 128]"
        },
        {
            "num": "04", "name": "碎片池化与打分\nFragmentPool & Head", "color": COLOR_AMBER, "bg": COLOR_AMBER_LIGHT, "border": COLOR_AMBER_BORDER,
            "in": "HF [N_f, 128]\nzS [G, 128]\n候选归属索引",
            "shape_in": "每候选局部碎片",
            "calc": "Query=zS, Key/Val=HF\n候选内 Softmax池化\nh_C^F: 碎片汇总表征\nMLP 兼容性打分头",
            "out": "候选兼容性得分 q_C\n(空解释候选赋 -inf)",
            "shape_out": "[G] (G=候选数)"
        },
        {
            "num": "05", "name": "CSA HardMax 聚合\nHardMaxCSAPooling", "color": COLOR_ROSE, "bg": COLOR_ROSE_LIGHT, "border": COLOR_ROSE_BORDER,
            "in": "q_C [G]\ncsa_keys (类别,亚类,加合物)\n候选 UID 列表",
            "shape_in": "同CSA多链候选",
            "calc": "δ_H = max(q_C)\n胜出候选 UID 追踪\n若全部空解释则标记\nneural_valid=False",
            "out": "CSA 神经得分 δ_H\n胜出候选 winning_uid",
            "shape_out": "[num_csas]\nlist[str]"
        },
        {
            "num": "06", "name": "有界残差晚期融合\nLateFusion & Loss", "color": BG_DARK, "bg": COLOR_CARD_BG, "border": COLOR_CARD_BORDER,
            "in": "δ_H [num_csas]\n规则基线 b_H [num_csas]\n训练集尺度标量 B",
            "shape_in": "规则 + 神经",
            "calc": "基线缩放: b_H / B\n有效CSA中心化: u_H\n残差: A * tanh(u_H)\ns_H = b_bar_H + r_H",
            "out": "最终排序得分 s_H\nListwise Ranking 损失",
            "shape_out": "[num_csas]\nScalar Loss"
        }
    ]

    sw = Inches(1.82)
    gap = Inches(0.16)
    left_start = Inches(0.8)
    top_pos = Inches(1.5)
    box_h = Inches(5.4)

    for i, s in enumerate(steps):
        cur_left = left_start + i * (sw + gap)
        # Background card
        box = slide2.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, cur_left, top_pos, sw, box_h)
        set_shape_flat(box, s["bg"], s["border"], 1.5)
        
        # Step number tag
        add_badge(slide2, cur_left + Inches(0.12), top_pos + Inches(0.12), Inches(0.4), Inches(0.24), s["num"], s["color"], TEXT_WHITE)
        
        # Text Frame
        tf = slide2.shapes.add_textbox(cur_left + Inches(0.1), top_pos + Inches(0.42), sw - Inches(0.2), box_h - Inches(0.5)).text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        
        # Module title
        p = tf.paragraphs[0]
        p.text = s["name"]
        p.font.name = FONT_TITLE
        p.font.size = Pt(11)
        p.font.bold = True
        p.font.color.rgb = s["color"]
        p.space_after = Pt(8)
        
        # Sections
        def add_sub_block(title, content, shape_info=None):
            p_t = tf.add_paragraph()
            p_t.text = f"▶ {title}"
            p_t.font.name = FONT_BODY
            p_t.font.size = Pt(9.5)
            p_t.font.bold = True
            p_t.font.color.rgb = TEXT_DARK
            p_t.space_after = Pt(2)
            
            p_c = tf.add_paragraph()
            p_c.text = content
            p_c.font.name = FONT_BODY
            p_c.font.size = Pt(8.5)
            p_c.font.color.rgb = TEXT_BODY
            p_c.space_after = Pt(2)
            
            if shape_info:
                p_s = tf.add_paragraph()
                p_s.text = f"[{shape_info}]"
                p_s.font.name = FONT_CODE
                p_s.font.size = Pt(8)
                p_s.font.bold = True
                p_s.font.color.rgb = s["color"]
                p_s.space_after = Pt(6)

        add_sub_block("输入 Input", s["in"], s["shape_in"])
        add_sub_block("计算核心", s["calc"])
        add_sub_block("输出 Output", s["out"], s["shape_out"])

        # Arrow connector to next step
        if i < len(steps) - 1:
            arrow_x = cur_left + sw
            add_connector_arrow(slide2, arrow_x, top_pos + Inches(2.7), arrow_x + gap, top_pos + Inches(2.7), s["color"])


    # =========================================================================
    # SLIDE 3: Module 1 & 2 Details: Spectrum Encoder & Heterogeneous Graph
    # =========================================================================
    slide3 = prs.slides.add_slide(blank_layout)
    add_header(slide3, "模块详解 (一)：Native 谱图编码器与候选局部异构图构建", "DETAILED MODULE ARCHITECTURE")

    col_w = Inches(5.66)
    col_h = Inches(5.5)
    col_top = Inches(1.5)
    
    # Left Column: NativeSpectrumEncoder
    col1_left = Inches(0.8)
    card1 = slide3.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, col1_left, col_top, col_w, col_h)
    set_shape_flat(card1, COLOR_CARD_BG, COLOR_BLUE_BORDER, 1.5)
    add_badge(slide3, col1_left + Inches(0.2), col_top + Inches(0.2), Inches(1.6), Inches(0.3), "谱图表征骨干网", COLOR_BLUE, TEXT_WHITE)

    tf_c1 = slide3.shapes.add_textbox(col1_left + Inches(0.2), col_top + Inches(0.6), col_w - Inches(0.4), col_h - Inches(0.8)).text_frame
    tf_c1.word_wrap = True
    p = tf_c1.paragraphs[0]
    p.text = "NativeSpectrumEncoder (置换等变谱图编码器)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(14)
    p.font.bold = True
    p.font.color.rgb = COLOR_BLUE
    p.space_after = Pt(8)

    add_bullet_point(tf_c1, "输入张量签名:", "")
    add_bullet_point(tf_c1, "  • precursor_mz:", "Tensor [B] float64 (前体母离子质量)", font_size=9.5)
    add_bullet_point(tf_c1, "  • polarity:", "Tensor [B] int64 (-1 负模态, +1 正模态, 0 未知)", font_size=9.5)
    add_bullet_point(tf_c1, "  • peak_mz / intensity:", "Tensor [B, N] float64 / float32 (上限1024峰)", font_size=9.5)
    add_bullet_point(tf_c1, "  • peak_mask:", "BoolTensor [B, N] (True=有效物理峰, False=Padding)", font_size=9.5)
    
    add_bullet_point(tf_c1, "多尺度物理特征投影:", "")
    add_bullet_point(tf_c1, "  • 峰质量 Fourier:", "64维连续三角波编码 (λ ∈ [0.001, 10000 Da])", font_size=9.5)
    add_bullet_point(tf_c1, "  • 前体差 Fourier:", "32维中性丢失差值编码 (Δm = peak_mz - precursor_mz)", font_size=9.5)
    add_bullet_point(tf_c1, "  • 峰强度投影:", "16维开方相对强度 MLP (sqrt(I / I_max))", font_size=9.5)
    add_bullet_point(tf_c1, "  • 峰 Token 拼接:", "Linear(64+32+16=112 ➜ 128) + LayerNorm", font_size=9.5)
    add_bullet_point(tf_c1, "  • 前体 Token:", "Linear(64+8=72 ➜ 128) + LayerNorm", font_size=9.5)
    add_bullet_point(tf_c1, "  • 全局 SPEC Token:", "可学习向量 [1, 1, 128] 放置在序列首位", font_size=9.5)

    add_bullet_point(tf_c1, "Transformer Backbone:", "2层 Pre-LN TransformerEncoderLayer, 4头注意力, GELU, FFN 256维。严格无位置编码 (保持物理谱峰置换等变性)。")
    add_bullet_point(tf_c1, "输出张量:", "① zS: [B, 128] 全谱全局向量 (来自SPEC输出)\n② Hpeak: [B, N, 128] 逐物理峰多跳上下文表征向量。")

    # Right Column: CandidateLocalGraph & Encoders
    col2_left = col1_left + col_w + Inches(0.4)
    card2 = slide3.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, col2_left, col_top, col_w, col_h)
    set_shape_flat(card2, COLOR_CARD_BG, COLOR_GREEN_BORDER, 1.5)
    add_badge(slide3, col2_left + Inches(0.2), col_top + Inches(0.2), Inches(1.6), Inches(0.3), "候选局部异构图", COLOR_GREEN, TEXT_WHITE)

    tf_c2 = slide3.shapes.add_textbox(col2_left + Inches(0.2), col_top + Inches(0.6), col_w - Inches(0.4), col_h - Inches(0.8)).text_frame
    tf_c2.word_wrap = True
    p = tf_c2.paragraphs[0]
    p.text = "CandidateLocalGraph 节点与边特征构建"
    p.font.name = FONT_TITLE
    p.font.size = Pt(14)
    p.font.bold = True
    p.font.color.rgb = COLOR_GREEN
    p.space_after = Pt(8)

    add_bullet_point(tf_c2, "3 类异构节点 (Node Types):", "")
    add_bullet_point(tf_c2, "  • P 节点 (Peak):", "候选所解释的实测峰。直接按索引切片自 Hpeak [Np, 128]，梯度可回传！", font_size=9.5)
    add_bullet_point(tf_c2, "  • F 节点 (Fragment):", "规则生成的理论碎片。mz(64D) + Δm(32D) + 电荷(8D) ➜ MLP ➜ [Nf, 128]", font_size=9.5)
    add_bullet_point(tf_c2, "  • R 节点 (Chain):", "候选脂肪酸链变量。共享可学习 Token ➜ [Nr, 128]", font_size=9.5)

    add_bullet_point(tf_c2, "6 类有向拓扑边 (3对双向关系):", "")
    add_bullet_point(tf_c2, "  • MATCH / REV_MATCH (P ↔ F):", "实测峰匹配理论碎片。边属性为 2D 容差偏差 [ppm/tol, |ppm|/tol] ➜ 32D", font_size=9.5)
    add_bullet_point(tf_c2, "  • RULE_PARENT (F_parent ↔ F_child):", "规则中性丢失/裂解衍生关系。边属性为中性丢失质量差 Fourier ➜ 32D", font_size=9.5)
    add_bullet_point(tf_c2, "  • USES_CHAIN (F ↔ R):", "理论碎片对特定链的从属。边属性为 2D 依赖标志 [is_direct, is_inherited] ➜ 32D", font_size=9.5)

    add_bullet_point(tf_c2, "零跨候选泄漏保障:", "图以单一候选为隔离边界建立局部图。绝对禁止候选间相互连边。在 Collate 中形成 CandidateGraphBatch。")
    add_bullet_point(tf_c2, "输出张量:", "① node_x: [N_total, 128] (统一整合 P, F, R 节点初始表征)\n② edge_emb: [E_total, 32] (统一 32 维边特征嵌入)。")


    # =========================================================================
    # SLIDE 4: Module 3 & 4 Details: Relation GNN & Fragment Pooling
    # =========================================================================
    slide4 = prs.slides.add_slide(blank_layout)
    add_header(slide4, "模块详解 (二)：谱图条件调制关系GNN与候选注意力打分", "DETAILED MODULE ARCHITECTURE")

    # Left Column: RelationGNN
    card1 = slide4.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, col1_left, col_top, col_w, col_h)
    set_shape_flat(card1, COLOR_CARD_BG, COLOR_PURPLE_BORDER, 1.5)
    add_badge(slide4, col1_left + Inches(0.2), col_top + Inches(0.2), Inches(1.6), Inches(0.3), "3层关系消息传递", COLOR_PURPLE, TEXT_WHITE)

    tf_c1 = slide4.shapes.add_textbox(col1_left + Inches(0.2), col_top + Inches(0.6), col_w - Inches(0.4), col_h - Inches(0.8)).text_frame
    tf_c1.word_wrap = True
    p = tf_c1.paragraphs[0]
    p.text = "RelationGNN (Spectrum-conditioned GNN)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(14)
    p.font.bold = True
    p.font.color.rgb = COLOR_PURPLE
    p.space_after = Pt(8)

    add_bullet_point(tf_c1, "核心输入:", "① node_x [N_total, 128]\n② edge_src, edge_dst [E], edge_type [E]\n③ edge_emb [E, 32], 全谱向量 zS [G, 128]")
    add_bullet_point(tf_c1, "Step 1: 节点特异性 FiLM 谱图条件调制:", "针对 P, F, R 节点分别计算：\nγ, β = MLP_type(zS)\nĥ_v = (1 + 0.1 · tanh(γ)) ⊙ LayerNorm(h_v) + 0.1 · tanh(β)\n以全局谱图环境自适应调节节点激活分布。")
    add_bullet_point(tf_c1, "Step 2: 关系感知多头自注意力机制 (4 Heads):", "对每条有向边 (u ➜ v, 关系 r):")
    add_bullet_point(tf_c1, "  • 注意力权重:", "α_uv = scatter_softmax( (Q_v)^T · (K_u + K_rel[r] + W_ek[r] · e_uv) / √d )", font_size=9.5)
    add_bullet_point(tf_c1, "  • 消息汇聚:", "m_v = ∑ α_uv · (V_u + V_rel[r] + W_ev[r] · e_uv)", font_size=9.5)
    add_bullet_point(tf_c1, "Step 3: Pre-LN FFN 与残差更新:", "h_att = h + W_o · m_v\nh^(l+1) = h_att + FFN( LayerNorm(h_att) )")
    add_bullet_point(tf_c1, "输出表征:", "完成 3 层深层拓扑传播，输出融合了实测峰、链和衍生关系的最新节点张量 H [N_total, 128]，并提取其中的理论碎片子集 HF [Nf, 128]。")

    # Right Column: Fragment Pooling & Head
    card2 = slide4.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, col2_left, col_top, col_w, col_h)
    set_shape_flat(card2, COLOR_CARD_BG, COLOR_AMBER_BORDER, 1.5)
    add_badge(slide4, col2_left + Inches(0.2), col_top + Inches(0.2), Inches(1.6), Inches(0.3), "碎片聚合与打分", COLOR_AMBER, TEXT_WHITE)

    tf_c2 = slide4.shapes.add_textbox(col2_left + Inches(0.2), col_top + Inches(0.6), col_w - Inches(0.4), col_h - Inches(0.8)).text_frame
    tf_c2.word_wrap = True
    p = tf_c2.paragraphs[0]
    p.text = "FragmentAttentionPooling & Compatibility Head"
    p.font.name = FONT_TITLE
    p.font.size = Pt(14)
    p.font.bold = True
    p.font.color.rgb = COLOR_AMBER
    p.space_after = Pt(8)

    add_bullet_point(tf_c2, "FragmentAttentionPooling (碎片注意力池化):", "")
    add_bullet_point(tf_c2, "  • 为什么不平均池化？", "不同碎片对于鉴定该候选的证据强度完全不同 (主产物离子 vs 冗余次级离子)。", font_size=9.5)
    add_bullet_point(tf_c2, "  • 全谱引导查询 (Query):", "q_S = W_q · zS (利用全谱信息寻找重要碎片)", font_size=9.5)
    add_bullet_point(tf_c2, "  • 碎片键值 (Key/Val):", "k_f = W_k · HF, v_f = W_v · HF", font_size=9.5)
    add_bullet_point(tf_c2, "  • 候选内 Softmax 权重:", "α_f = exp(q_S^T k_f / √d) / ∑ exp(q_S^T k_j / √d)", font_size=9.5)
    add_bullet_point(tf_c2, "  • 候选碎片综合向量:", "h_C^F = ∑ α_f · v_f ➜ 维度 [G, 128] (G 为总候选数)", font_size=9.5)

    add_bullet_point(tf_c2, "CandidateCompatibilityHead (候选兼容性打分头):", "")
    add_bullet_point(tf_c2, "  • 特征融合 MLP1:", "h_C = Linear( [h_C^F; zS] (256维) ➜ 128 ) + GELU + LN", font_size=9.5)
    add_bullet_point(tf_c2, "  • 标量打分 MLP2:", "q_C = Linear( [h_C; zS] (256维) ➜ 64 ➜ 1 ) (零初始化末层)", font_size=9.5)
    add_bullet_point(tf_c2, "空解释碎片防御机制:", "若某候选在规则下未能解释任何实测峰 (Nf=0 或无效)，通过 mask 强制设置 q_C = -inf，杜绝无证据凭空幻觉打分。")
    add_bullet_point(tf_c2, "输出项:", "候选兼容性打分向量 q_C [G]。")


    # =========================================================================
    # SLIDE 5: Module 5 & 6 Details: HardMax CSA Pooling & Bounded Residual Late Fusion
    # =========================================================================
    slide5 = prs.slides.add_slide(blank_layout)
    add_header(slide5, "模块详解 (三)：CSA HardMax 聚合与有界残差晚期融合", "DETAILED MODULE ARCHITECTURE")

    # Left Column: HardMaxCSAPooling
    card1 = slide5.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, col1_left, col_top, col_w, col_h)
    set_shape_flat(card1, COLOR_CARD_BG, COLOR_ROSE_BORDER, 1.5)
    add_badge(slide5, col1_left + Inches(0.2), col_top + Inches(0.2), Inches(1.6), Inches(0.3), "CSA 层级聚合", COLOR_ROSE, TEXT_WHITE)

    tf_c1 = slide5.shapes.add_textbox(col1_left + Inches(0.2), col_top + Inches(0.6), col_w - Inches(0.4), col_h - Inches(0.8)).text_frame
    tf_c1.word_wrap = True
    p = tf_c1.paragraphs[0]
    p.text = "HardMaxCSAPooling (CSA 聚合机制)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(14)
    p.font.bold = True
    p.font.color.rgb = COLOR_ROSE
    p.space_after = Pt(8)

    add_bullet_point(tf_c1, "为什么聚合到 CSA？", "脂质鉴定的核心评价层级是 CSA=(class_key, subclass_key, adduct)，即类别、亚类和加合物形式。链异构体是同 CSA 下的不同解释，不能混作独立真假标签。")
    add_bullet_point(tf_c1, "输入项:", "① q_C [G] (所有候选的神经兼容性得分)\n② graph_to_csa [G] (候选所属 CSA 索引映射)\n③ candidate_uids [G] (候选全局唯一标识符)")
    add_bullet_point(tf_c1, "HardMax 聚合计算:", "")
    add_bullet_point(tf_c1, "  • 神经得分聚合:", "δ_H = max_{C ∈ CSA_H} q_C (保留同 CSA 下的最强候选得分)", font_size=9.5)
    add_bullet_point(tf_c1, "  • 胜出候选标识:", "winning_cand_uid = candidate_uids[ argmax_{C ∈ CSA_H} q_C ]", font_size=9.5)
    add_bullet_point(tf_c1, "  • 平局检测:", "严格确定性平局收集 (return_ties)，杜绝随机选胜出者。", font_size=9.5)
    add_bullet_point(tf_c1, "无效候选防御 (Fallback):", "若某 CSA 内所有候选均为有效碎片缺失，置 δ_H = 0，标记 csa_neural_valid = False，平滑降级到纯规则基线。")
    add_bullet_point(tf_c1, "输出项:", "① δ_H: [num_csas] 各 CSA 神经聚合得分\n② winning_cand_uid: [num_csas] 胜出候选 UID\n③ csa_neural_valid: [num_csas] Bool 掩码。")

    # Right Column: BoundedResidualLateFusion
    card2 = slide5.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, col2_left, col_top, col_w, col_h)
    set_shape_flat(card2, COLOR_CARD_BG, BG_DARK, 1.5)
    add_badge(slide5, col2_left + Inches(0.2), col_top + Inches(0.2), Inches(1.6), Inches(0.3), "双曲正切有界融合", BG_DARK, TEXT_WHITE)

    tf_c2 = slide5.shapes.add_textbox(col2_left + Inches(0.2), col_top + Inches(0.6), col_w - Inches(0.4), col_h - Inches(0.8)).text_frame
    tf_c2.word_wrap = True
    p = tf_c2.paragraphs[0]
    p.text = "BoundedResidualLateFusion (有界残差融合)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(14)
    p.font.bold = True
    p.font.color.rgb = TEXT_DARK
    p.space_after = Pt(8)

    add_bullet_point(tf_c2, "设计哲学: 规则为纲，神经为辅", "规则基线蕴含强化学约束，神经网络仅作为可控残差扰动，绝对保证数值稳定与物理可解释性！")
    add_bullet_point(tf_c2, "五步数学融合公式:", "")
    add_bullet_point(tf_c2, "  1. 基线尺度缩放:", "b̄_H = b_H / B (其中 B = P99(|b_H|) 严格拟合自训练集)", font_size=9.5)
    add_bullet_point(tf_c2, "  2. 同谱均值中心化:", "u_H = δ_H - mean_{valid}(δ_H) (消除不同谱绝对打分基底漂移)", font_size=9.5)
    add_bullet_point(tf_c2, "  3. 振幅自适应约束:", "A = A_max · sigmoid(a_raw) (默认 A_max = 0.5, 初始 A ≈ 0.05)", font_size=9.5)
    add_bullet_point(tf_c2, "  4. 双曲正切残差限制:", "r_H = A · tanh(u_H) ∈ [-0.5, +0.5] (无效 CSA 强制 r_H = 0)", font_size=9.5)
    add_bullet_point(tf_c2, "  5. 最终融合排序得分:", "s_H = b̄_H + r_H = (b_H / B) + A · tanh(u_H)", font_size=9.5)
    add_bullet_point(tf_c2, "Listwise 训练损失函数 (loss.py):", "L = [ log ∑ exp(s_H / T) - log ∑_{pos} exp(s_H / T) ] + 10⁻³ · mean(r_H²)\n仅当真实 CSA 出现在预算池中且池中至少有两个 CSA 时计算排序损失。")
    add_bullet_point(tf_c2, "输出项:", "最终 CSA 排序得分向量 s_H [num_csas]、有界残差 r_H、缩放基线 b̄_H。")


    # =========================================================================
    # SLIDE 6: Training Lifecycle & Master I/O Specification Table
    # =========================================================================
    slide6 = prs.slides.add_slide(blank_layout)
    add_header(slide6, "训练全生命周期 (Phase 0~5) 与各模块输入输出总览表", "TRAINING LIFECYCLE & I/O SPECIFICATION")

    # Top Half: 4 Training Phases
    phase_card_top = Inches(1.4)
    phase_card_h = Inches(1.8)
    phase_w = Inches(2.78)
    phase_gap = Inches(0.18)

    phases = [
        ("Phase 0 & 1", "理论谱自监督预训练", COLOR_BLUE,
         "• 数据: 415,967 条 MoNA 唯一理论谱\n• 任务: Mass View 单质量遮挡预测 (1 Da bin + 残差) + Intensity View 20% 强度预测\n• 产物: encoder_best.pt 骨干权重"),
        ("Phase 2", "实验谱域自监督适配", COLOR_GREEN,
         "• 数据: 43,338 条 Broad 实验谱 (包含未知分辨率)\n• 策略: 80% 实验谱 + 20% 理论谱 Replay\n• 目标: 解决实验噪声与仪器响应差异"),
        ("Phase 3", "LipidExplorer 图证据导出", COLOR_AMBER,
         "• 数据: 73,523 条实验候选总体 (含257漏召回)\n• 规范: 统一规则库参数，严格无真值注入\n• 产物: EvidenceSnapshot 规范化缓存"),
        ("Phase 4 & 5", "CSA 关系重排微调与评估", COLOR_PURPLE,
         "• 协议: 20 CSA × 5 候选预算, Listwise 损失\n• 对照: A0规则基线 / A1随机 / A2理论 / A3适配\n• 指标: Budget-aware MRR & Top-1")
    ]

    for idx, (p_tag, p_title, p_col, p_desc) in enumerate(phases):
        p_left = col1_left + idx * (phase_w + phase_gap)
        p_box = slide6.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, p_left, phase_card_top, phase_w, phase_card_h)
        set_shape_flat(p_box, COLOR_CARD_BG, p_col, 1.2)
        add_badge(slide6, p_left + Inches(0.1), phase_card_top + Inches(0.1), Inches(1.1), Inches(0.24), p_tag, p_col, TEXT_WHITE)
        
        tf_p = slide6.shapes.add_textbox(p_left + Inches(0.1), phase_card_top + Inches(0.38), phase_w - Inches(0.2), phase_card_h - Inches(0.4)).text_frame
        tf_p.word_wrap = True
        tf_p.margin_left = tf_p.margin_right = tf_p.margin_top = tf_p.margin_bottom = 0
        p = tf_p.paragraphs[0]
        p.text = p_title
        p.font.name = FONT_TITLE
        p.font.size = Pt(11)
        p.font.bold = True
        p.font.color.rgb = TEXT_DARK
        p.space_after = Pt(4)
        
        p_b = tf_p.add_paragraph()
        p_b.text = p_desc
        p_b.font.name = FONT_BODY
        p_b.font.size = Pt(8.5)
        p_b.font.color.rgb = TEXT_BODY

    # Bottom Half: Master I/O Specification Table
    table_top = Inches(3.4)
    table_left = Inches(0.8)
    table_w = Inches(11.733)
    table_h = Inches(3.6)

    rows = 7
    cols = 4
    table_shape = slide6.shapes.add_table(rows, cols, table_left, table_top, table_w, table_h)
    tbl = table_shape.table
    tbl.columns[0].width = Inches(2.2)
    tbl.columns[1].width = Inches(3.4)
    tbl.columns[2].width = Inches(3.4)
    tbl.columns[3].width = Inches(2.733)

    table_data = [
        ("系统模块 / 阶段", "输入 (Inputs & Types)", "输出 (Outputs & Shapes)", "关键物理语义 / 核心机制"),
        ("LipidExplorer 规则引擎", "① libraryadd.xml (517规则, 20加合物)\n② 实测谱 (precursor, polarity, peaks)\n③ 容差 (10 ppm), 分类预算 (30)", "① 普通候选空间 (Ordinary CSA)\n② 规则基线得分 b_H\n③ 实测与理论匹配证据峰", "基于化学物理约束的理论裂解生成与确定性匹配打分。不注入真实结构。"),
        ("EvidenceSnapshot 导出合同", "LipidExplorer 鉴定输出 + 谱图元数据\n(包含物理峰表、候选结构、碎片定义)", "EvidenceSnapshot 结构体:\n• spectrum (P 峰列表)\n• materialized_candidates (F, R)", "建立候选-碎片-实测峰拓扑关联，生成无碰撞确定性 UID，隔离引擎与学习层。"),
        ("NativeSpectrumEncoder", "• precursor_mz: [B] float64\n• polarity: [B] int64\n• peak_mz, peak_intensity: [B, N]\n• peak_mask: [B, N] bool", "• zS: [B, 128] 全谱向量\n• Hpeak: [B, N, 128] 逐峰向量", "质量/前体差连续三角 Fourier 编码 + 开方强度 MLP + 2层置换等变 Transformer。"),
        ("局部异构图与关系编码器", "• Hpeak 切片 (P 节点)\n• Fragment (mz, Δm, charge) (F 节点)\n• Chain Token (R 节点), 6类有向边", "• node_x: [N_total, 128]\n• edge_emb: [E_total, 32]\n• graph_to_spectrum, graph_to_csa", "严格候选局部隔离 (Zero cross-candidate leakage)。边属性涵盖 ppm 偏差、中性丢失差与链依赖。"),
        ("RelationGNN & 碎片池化", "• node_x [N, 128], edge_emb [E, 32]\n• zS [G, 128] 全谱上下文\n• 候选所属索引映射", "• HF: [Nf, 128] 更新后碎片表征\n• h_C^F: [G, 128] 候选池化表征\n• q_C: [G] 候选兼容性得分", "3层全谱 FiLM 调制 + 6关系多头自注意力。以全谱为 Query 对碎片做注意力池化，空碎片赋 -inf。"),
        ("CSA 聚合与有界残差融合", "• q_C: [G] 候选得分\n• 规则基线 b_H: [num_csas]\n• 尺度因子 B = P99(|b_H|)", "• s_H: [num_csas] 最终融合得分\n• winning_cand_uid: 胜出候选\n• r_H: [num_csas] 有界残差", "HardMax 聚合到 CSA。基线按 B 归一化，神经打分谱内均值中心化，tanh 限制在 ±0.5 内，规则兜底。")
    ]

    for r_idx, row_content in enumerate(table_data):
        for c_idx, text in enumerate(row_content):
            cell = tbl.cell(r_idx, c_idx)
            cell.text = text
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = Inches(0.08)
            cell.margin_right = Inches(0.08)
            cell.margin_top = Inches(0.05)
            cell.margin_bottom = Inches(0.05)
            
            p = cell.text_frame.paragraphs[0]
            p.font.name = FONT_BODY
            if r_idx == 0:
                cell.fill.solid()
                cell.fill.fore_color.rgb = HEADER_DARK
                p.font.bold = True
                p.font.size = Pt(9.5)
                p.font.color.rgb = TEXT_WHITE
            else:
                cell.fill.solid()
                cell.fill.fore_color.rgb = RGBColor(255, 255, 255) if r_idx % 2 == 1 else RGBColor(248, 250, 252)
                p.font.size = Pt(8)
                p.font.color.rgb = TEXT_DARK
                if c_idx == 0:
                    p.font.bold = True

    # Save to disk
    prs.save(str(output_path))
    print(f"Successfully generated PowerPoint presentation at: {output_path}")

if __name__ == "__main__":
    out_file = Path("/data1/xiahy/software/rerank_system_architecture.pptx")
    build_presentation(out_file)

