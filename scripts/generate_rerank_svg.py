#!/usr/bin/env python3
"""
Generate a professional standalone SVG vector graphic for the
LipidExplorer Candidate Relation Reranker project.

Can be opened in any browser, or directly inserted into PowerPoint and
converted into native Office Shapes via 'Convert to Shape' (转换为形状).
"""

from pathlib import Path

def generate_svg(output_path: Path):
    svg_content = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1600 1100" width="1600" height="1100" style="background:#0F172A; font-family:'Segoe UI', 'PingFang SC', 'Microsoft YaHei', sans-serif;">
  <defs>
    <!-- Gradients -->
    <linearGradient id="grad-blue" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#1E3A8A" stop-opacity="0.8"/>
      <stop offset="100%" stop-color="#1E40AF" stop-opacity="0.4"/>
    </linearGradient>
    <linearGradient id="grad-green" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#064E3B" stop-opacity="0.8"/>
      <stop offset="100%" stop-color="#065F46" stop-opacity="0.4"/>
    </linearGradient>
    <linearGradient id="grad-purple" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#4C1D95" stop-opacity="0.8"/>
      <stop offset="100%" stop-color="#5B21B6" stop-opacity="0.4"/>
    </linearGradient>
    <linearGradient id="grad-amber" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#78350F" stop-opacity="0.8"/>
      <stop offset="100%" stop-color="#92400E" stop-opacity="0.4"/>
    </linearGradient>
    <linearGradient id="grad-rose" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#881337" stop-opacity="0.8"/>
      <stop offset="100%" stop-color="#9F1239" stop-opacity="0.4"/>
    </linearGradient>
    <linearGradient id="grad-dark" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#1E293B" stop-opacity="0.9"/>
      <stop offset="100%" stop-color="#0F172A" stop-opacity="0.9"/>
    </linearGradient>

    <!-- Markers -->
    <marker id="arrow" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#38BDF8"/>
    </marker>
    <marker id="arrow-green" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#34D399"/>
    </marker>
    <marker id="arrow-purple" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#A78BFA"/>
    </marker>
    <marker id="arrow-amber" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#FBBF24"/>
    </marker>
    <marker id="arrow-rose" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#FB7185"/>
    </marker>
    <marker id="arrow-slate" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#94A3B8"/>
    </marker>

    <!-- Filters for soft shadow -->
    <filter id="shadow" x="-5%" y="-5%" width="110%" height="110%">
      <feDropShadow dx="0" dy="4" stdDeviation="6" flood-color="#000" flood-opacity="0.3"/>
    </filter>
  </defs>

  <!-- Title Header -->
  <g transform="translate(60, 40)">
    <text x="0" y="30" font-size="28" font-weight="800" fill="#F8FAFC" letter-spacing="0.5">LIPIDEXPLORER CANDIDATE RELATION RERANKER</text>
    <text x="0" y="60" font-size="15" font-weight="500" fill="#94A3B8">端到端架构与各模块输入输出全景图 (End-to-End Architecture &amp; Input/Output Specification)</text>
    <rect x="1330" y="10" width="150" height="32" rx="16" fill="#1E293B" stroke="#334155" stroke-width="1"/>
    <text x="1405" y="31" font-size="12" font-weight="700" fill="#38BDF8" text-anchor="middle">PPT可转矢量图</text>
  </g>

  <!-- ========================================================================= -->
  <!-- ZONE 1: INPUT & RULE ENGINE (TOP ROW) -->
  <!-- ========================================================================= -->

  <!-- Spectrum Input Box -->
  <g transform="translate(60, 120)" filter="url(#shadow)">
    <rect width="320" height="150" rx="12" fill="url(#grad-blue)" stroke="#38BDF8" stroke-width="1.5"/>
    <rect x="16" y="14" width="76" height="22" rx="4" fill="#2563EB"/>
    <text x="54" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">输入谱图</text>
    <text x="100" y="30" font-size="14" font-weight="700" fill="#F8FAFC">实测 MS2 谱图输入</text>
    <line x1="16" y1="46" x2="304" y2="46" stroke="#1E40AF" stroke-width="1"/>
    
    <text x="16" y="66" font-size="11" font-weight="600" fill="#93C5FD">● 前体离子:</text>
    <text x="86" y="66" font-size="11" fill="#E2E8F0">precursor_mz (float64), polarity</text>
    <text x="16" y="86" font-size="11" font-weight="600" fill="#93C5FD">● 实测峰表:</text>
    <text x="86" y="86" font-size="11" fill="#E2E8F0">peak_mz [B, N], intensity [B, N]</text>
    <text x="16" y="106" font-size="11" font-weight="600" fill="#93C5FD">● 物理掩码:</text>
    <text x="86" y="106" font-size="11" fill="#E2E8F0">peak_mask [B, N] (True=有效峰)</text>
    <text x="16" y="126" font-size="11" font-weight="600" fill="#93C5FD">● 维度上限:</text>
    <text x="86" y="126" font-size="11" fill="#38BDF8">N ≤ 1024 peaks (确定性保长)</text>
  </g>

  <!-- Rule Library Box -->
  <g transform="translate(420, 120)" filter="url(#shadow)">
    <rect width="320" height="150" rx="12" fill="url(#grad-green)" stroke="#34D399" stroke-width="1.5"/>
    <rect x="16" y="14" width="76" height="22" rx="4" fill="#059669"/>
    <text x="54" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">规则先验</text>
    <text x="100" y="30" font-size="14" font-weight="700" fill="#F8FAFC">libraryadd.xml 规则库</text>
    <line x1="16" y1="46" x2="304" y2="46" stroke="#065F46" stroke-width="1"/>

    <text x="16" y="66" font-size="11" font-weight="600" fill="#A7F3D0">● 规则定义:</text>
    <text x="86" y="66" font-size="11" fill="#E2E8F0">517 条脂质类规则, 20 种加合物</text>
    <text x="16" y="86" font-size="11" font-weight="600" fill="#A7F3D0">● 理论产物:</text>
    <text x="86" y="86" font-size="11" fill="#E2E8F0">10,089 个规则内 Product Ion</text>
    <text x="16" y="106" font-size="11" font-weight="600" fill="#A7F3D0">● 裂解约束:</text>
    <text x="86" y="106" font-size="11" fill="#E2E8F0">链枚举、中性丢失、取代基公式</text>
    <text x="16" y="126" font-size="11" font-weight="600" fill="#A7F3D0">● 鉴定参数:</text>
    <text x="86" y="126" font-size="11" fill="#34D399">tol=10 ppm, budget=30/class</text>
  </g>

  <!-- LipidExplorer Engine Box -->
  <g transform="translate(780, 120)" filter="url(#shadow)">
    <rect width="360" height="150" rx="12" fill="url(#grad-amber)" stroke="#FBBF24" stroke-width="1.5"/>
    <rect x="16" y="14" width="86" height="22" rx="4" fill="#D97706"/>
    <text x="59" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">科学计算引擎</text>
    <text x="110" y="30" font-size="14" font-weight="700" fill="#F8FAFC">LipidExplorer 鉴定与评分</text>
    <line x1="16" y1="46" x2="344" y2="46" stroke="#92400E" stroke-width="1"/>

    <text x="16" y="66" font-size="11" font-weight="600" fill="#FDE68A">● 输入:</text>
    <text x="64" y="66" font-size="11" fill="#E2E8F0">前体 + 谱峰 + XML规则 + 容差 (无GT)</text>
    <text x="16" y="86" font-size="11" font-weight="600" fill="#FDE68A">● 计算:</text>
    <text x="64" y="86" font-size="11" fill="#E2E8F0">前体匹配 ➜ 链组合 ➜ 理论碎片 ➜ 峰匹配打分</text>
    <text x="16" y="106" font-size="11" font-weight="600" fill="#FDE68A">● 输出:</text>
    <text x="64" y="106" font-size="11" fill="#E2E8F0">Ordinary CSA 候选池, 规则基线得分 b_H</text>
    <text x="16" y="126" font-size="11" font-weight="600" fill="#FDE68A">● 特性:</text>
    <text x="64" y="126" font-size="11" fill="#FBBF24">可追溯至匹配峰, 冻结参数保证一致性</text>
  </g>

  <!-- Evidence Exporter Box -->
  <g transform="translate(1180, 120)" filter="url(#shadow)">
    <rect width="360" height="150" rx="12" fill="url(#grad-dark)" stroke="#94A3B8" stroke-width="1.5"/>
    <rect x="16" y="14" width="76" height="22" rx="4" fill="#475569"/>
    <text x="54" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">数据契约</text>
    <text x="100" y="30" font-size="14" font-weight="700" fill="#F8FAFC">EvidenceSnapshot 结构化导出</text>
    <line x1="16" y1="46" x2="344" y2="46" stroke="#334155" stroke-width="1"/>

    <text x="16" y="66" font-size="11" font-weight="600" fill="#CBD5E1">● 确定性UID:</text>
    <text x="96" y="66" font-size="11" fill="#E2E8F0">peak_uid, frag_uid, cand_uid (SHA256)</text>
    <text x="16" y="86" font-size="11" font-weight="600" fill="#CBD5E1">● 结构化要素:</text>
    <text x="96" y="86" font-size="11" fill="#E2E8F0">物理峰P, 理论碎片F, 链节点R</text>
    <text x="16" y="106" font-size="11" font-weight="600" fill="#CBD5E1">● 拓扑有向边:</text>
    <text x="96" y="106" font-size="11" fill="#E2E8F0">MATCH, RULE_PARENT, USES_CHAIN</text>
    <text x="16" y="126" font-size="11" font-weight="600" fill="#CBD5E1">● 输出格式:</text>
    <text x="96" y="126" font-size="11" fill="#38BDF8">Parquet / JSON 规范化快照</text>
  </g>

  <!-- Connectors in Zone 1 -->
  <path d="M 380 195 L 420 195" stroke="#38BDF8" stroke-width="2" marker-end="url(#arrow)"/>
  <path d="M 740 195 L 780 195" stroke="#34D399" stroke-width="2" marker-end="url(#arrow-green)"/>
  <path d="M 1140 195 L 1180 195" stroke="#FBBF24" stroke-width="2" marker-end="url(#arrow-amber)"/>

  <!-- ========================================================================= -->
  <!-- ZONE 2: NEURAL RERANKER (MIDDLE & LOWER ZONE) -->
  <!-- ========================================================================= -->

  <!-- Outer Boundary Container -->
  <rect x="50" y="310" width="1500" height="740" rx="16" fill="#131C31" stroke="#1E293B" stroke-width="2"/>
  <text x="80" y="340" font-size="16" font-weight="800" fill="#38BDF8">DEEP CANDIDATE RELATION RERANKER 内部计算链与模块流转</text>

  <!-- MODULE 1: Native Spectrum Encoder -->
  <g transform="translate(80, 360)" filter="url(#shadow)">
    <rect width="320" height="420" rx="12" fill="url(#grad-blue)" stroke="#38BDF8" stroke-width="1.5"/>
    <rect x="16" y="14" width="86" height="22" rx="4" fill="#2563EB"/>
    <text x="59" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">模块 01</text>
    <text x="110" y="30" font-size="13" font-weight="700" fill="#F8FAFC">Native 谱图编码器</text>
    <text x="16" y="52" font-size="10" font-weight="600" fill="#93C5FD">NativeSpectrumEncoder</text>
    <line x1="16" y1="62" x2="304" y2="62" stroke="#1E40AF" stroke-width="1"/>

    <text x="16" y="82" font-size="11" font-weight="700" fill="#F8FAFC">【输入】</text>
    <text x="16" y="100" font-size="10.5" fill="#E2E8F0">• precursor_mz [B] (float64)</text>
    <text x="16" y="118" font-size="10.5" fill="#E2E8F0">• polarity [B] (int: -1, 0, +1)</text>
    <text x="16" y="136" font-size="10.5" fill="#E2E8F0">• peak_mz [B, N], peak_intensity [B, N]</text>
    <text x="16" y="154" font-size="10.5" fill="#E2E8F0">• peak_mask [B, N] (Bool)</text>

    <text x="16" y="180" font-size="11" font-weight="700" fill="#F8FAFC">【内部物理编码机制】</text>
    <text x="16" y="198" font-size="10.5" fill="#E2E8F0">• 质量 Fourier (64D): 连续正余弦基底</text>
    <text x="16" y="216" font-size="10.5" fill="#E2E8F0">• 前体差 Fourier (32D): Δm = m/z - prec</text>
    <text x="16" y="234" font-size="10.5" fill="#E2E8F0">• 相对强度 (16D): sqrt(I / I_max) ➜ MLP</text>
    <text x="16" y="252" font-size="10.5" fill="#E2E8F0">• 峰 Token: 64+32+16=112 ➜ Linear 128D</text>
    <text x="16" y="270" font-size="10.5" fill="#E2E8F0">• 前体 Token: 64+8=72 ➜ Linear 128D</text>
    <text x="16" y="288" font-size="10.5" fill="#E2E8F0">• SPEC Token: 可学习向量 [1, 1, 128]</text>

    <text x="16" y="314" font-size="11" font-weight="700" fill="#F8FAFC">【Transformer Backbone】</text>
    <text x="16" y="332" font-size="10.5" fill="#E2E8F0">• 2层 Pre-LN TransformerEncoderLayer</text>
    <text x="16" y="350" font-size="10.5" fill="#E2E8F0">• 4头自注意力, GELU, FFN 256维</text>
    <text x="16" y="368" font-size="10.5" fill="#38BDF8">• 严格无位置编码 (保持峰置换等变性)</text>

    <line x1="16" y1="380" x2="304" y2="380" stroke="#1E40AF" stroke-width="1"/>
    <text x="16" y="398" font-size="11" font-weight="700" fill="#93C5FD">【输出】</text>
    <text x="64" y="398" font-size="11" font-weight="700" fill="#38BDF8">zS [B, 128] &amp; Hpeak [B, N, 128]</text>
  </g>

  <!-- MODULE 2: Candidate Local Heterogeneous Graph -->
  <g transform="translate(440, 360)" filter="url(#shadow)">
    <rect width="320" height="420" rx="12" fill="url(#grad-green)" stroke="#34D399" stroke-width="1.5"/>
    <rect x="16" y="14" width="86" height="22" rx="4" fill="#059669"/>
    <text x="59" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">模块 02</text>
    <text x="110" y="30" font-size="13" font-weight="700" fill="#F8FAFC">候选局部异构图构建</text>
    <text x="16" y="52" font-size="10" font-weight="600" fill="#A7F3D0">CandidateLocalGraph &amp; Batch</text>
    <line x1="16" y1="62" x2="304" y2="62" stroke="#065F46" stroke-width="1"/>

    <text x="16" y="82" font-size="11" font-weight="700" fill="#F8FAFC">【输入】</text>
    <text x="16" y="100" font-size="10.5" fill="#E2E8F0">• Hpeak 切片 (根据峰索引)</text>
    <text x="16" y="118" font-size="10.5" fill="#E2E8F0">• 理论碎片 (m/z, Δm, 电荷)</text>
    <text x="16" y="136" font-size="10.5" fill="#E2E8F0">• 候选脂肪酸链变量定义</text>
    <text x="16" y="154" font-size="10.5" fill="#E2E8F0">• 拓扑边原始属性 (ppm, 质量差, 依赖)</text>

    <text x="16" y="180" font-size="11" font-weight="700" fill="#F8FAFC">【3类异构节点嵌入】</text>
    <text x="16" y="198" font-size="10.5" fill="#E2E8F0">• P (实测峰): Hpeak 切片 [Np, 128]</text>
    <text x="16" y="216" font-size="10.5" fill="#E2E8F0">• F (理论碎片): Fourier+Charge [Nf, 128]</text>
    <text x="16" y="234" font-size="10.5" fill="#E2E8F0">• R (链节点): 可学习共享 Token [Nr, 128]</text>

    <text x="16" y="260" font-size="11" font-weight="700" fill="#F8FAFC">【6类有向边统一编码 (32D)】</text>
    <text x="16" y="278" font-size="10.5" fill="#E2E8F0">• MATCH / REV_MATCH (P ↔ F): 容差偏差</text>
    <text x="16" y="296" font-size="10.5" fill="#E2E8F0">• RULE_PARENT (F ↔ F): 中性丢失傅里叶</text>
    <text x="16" y="314" font-size="10.5" fill="#E2E8F0">• USES_CHAIN (F ↔ R): 直接/继承从属</text>

    <text x="16" y="340" font-size="11" font-weight="700" fill="#34D399">【核心约束】</text>
    <text x="16" y="358" font-size="10.5" fill="#E2E8F0">• 严格候选局部隔离 (跨候选连边=0)</text>

    <line x1="16" y1="380" x2="304" y2="380" stroke="#065F46" stroke-width="1"/>
    <text x="16" y="398" font-size="11" font-weight="700" fill="#A7F3D0">【输出】</text>
    <text x="64" y="398" font-size="11" font-weight="700" fill="#34D399">node_x [N, 128], edge_emb [E, 32]</text>
  </g>

  <!-- MODULE 3: Relation GNN -->
  <g transform="translate(800, 360)" filter="url(#shadow)">
    <rect width="320" height="420" rx="12" fill="url(#grad-purple)" stroke="#A78BFA" stroke-width="1.5"/>
    <rect x="16" y="14" width="86" height="22" rx="4" fill="#7C3AED"/>
    <text x="59" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">模块 03</text>
    <text x="110" y="30" font-size="13" font-weight="700" fill="#F8FAFC">谱图调制关系 GNN</text>
    <text x="16" y="52" font-size="10" font-weight="600" fill="#DDD6FE">RelationGNN (3层堆叠)</text>
    <line x1="16" y1="62" x2="304" y2="62" stroke="#5B21B6" stroke-width="1"/>

    <text x="16" y="82" font-size="11" font-weight="700" fill="#F8FAFC">【输入】</text>
    <text x="16" y="100" font-size="10.5" fill="#E2E8F0">• node_x [N_total, 128]</text>
    <text x="16" y="118" font-size="10.5" fill="#E2E8F0">• edge_src, edge_dst [E], edge_type [E]</text>
    <text x="16" y="136" font-size="10.5" fill="#E2E8F0">• edge_emb [E, 32]</text>
    <text x="16" y="154" font-size="10.5" fill="#E2E8F0">• 全谱向量 zS [G, 128]</text>

    <text x="16" y="180" font-size="11" font-weight="700" fill="#F8FAFC">【3大计算步骤 (Layer 1~3)】</text>
    <text x="16" y="198" font-size="10.5" fill="#E2E8F0">1. FiLM 节点条件调制 (按P, F, R类型):</text>
    <text x="26" y="216" font-size="10" fill="#DDD6FE">ĥ = (1 + 0.1·tanh(γ)) ⊙ LN(h) + 0.1·tanh(β)</text>
    <text x="16" y="238" font-size="10.5" fill="#E2E8F0">2. 关系多头注意力 (4 Heads, head_dim=32):</text>
    <text x="26" y="256" font-size="10" fill="#DDD6FE">α_uv = softmax( (Q_v)^T (K_u + K_r + W_e e) / √d )</text>
    <text x="26" y="274" font-size="10" fill="#DDD6FE">m_v = ∑ α_uv (V_u + V_r + W_ev e)</text>
    <text x="16" y="296" font-size="10.5" fill="#E2E8F0">3. Pre-LN FFN 与残差更新:</text>
    <text x="26" y="314" font-size="10" fill="#DDD6FE">h^(l+1) = h + W_o m_v + FFN(LN(h + W_o m_v))</text>

    <text x="16" y="342" font-size="11" font-weight="700" fill="#A78BFA">【物理语义】</text>
    <text x="16" y="360" font-size="10.5" fill="#E2E8F0">利用谱图背景融合实测-理论-链多跳证据</text>

    <line x1="16" y1="380" x2="304" y2="380" stroke="#5B21B6" stroke-width="1"/>
    <text x="16" y="398" font-size="11" font-weight="700" fill="#DDD6FE">【输出】</text>
    <text x="64" y="398" font-size="11" font-weight="700" fill="#A78BFA">更新节点 H [N, 128] ➜ HF [Nf, 128]</text>
  </g>

  <!-- MODULE 4: Pooling & Compatibility Head -->
  <g transform="translate(1160, 360)" filter="url(#shadow)">
    <rect width="360" height="420" rx="12" fill="url(#grad-amber)" stroke="#FBBF24" stroke-width="1.5"/>
    <rect x="16" y="14" width="86" height="22" rx="4" fill="#D97706"/>
    <text x="59" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">模块 04</text>
    <text x="110" y="30" font-size="13" font-weight="700" fill="#F8FAFC">碎片注意力池化与打分</text>
    <text x="16" y="52" font-size="10" font-weight="600" fill="#FDE68A">FragmentAttentionPooling &amp; Head</text>
    <line x1="16" y1="62" x2="344" y2="62" stroke="#92400E" stroke-width="1"/>

    <text x="16" y="82" font-size="11" font-weight="700" fill="#F8FAFC">【输入】</text>
    <text x="16" y="100" font-size="10.5" fill="#E2E8F0">• GNN 更新后的碎片表征 HF [Nf, 128]</text>
    <text x="16" y="118" font-size="10.5" fill="#E2E8F0">• 全谱向量 zS [G, 128]</text>
    <text x="16" y="136" font-size="10.5" fill="#E2E8F0">• 碎片到候选图映射索引 frag_graph_idx</text>

    <text x="16" y="162" font-size="11" font-weight="700" fill="#F8FAFC">【FragmentAttentionPooling 计算】</text>
    <text x="16" y="180" font-size="10.5" fill="#E2E8F0">• Query: q_S = W_q · zS (全谱探针)</text>
    <text x="16" y="198" font-size="10.5" fill="#E2E8F0">• Key/Val: k_f = W_k · HF, v_f = W_v · HF</text>
    <text x="16" y="216" font-size="10.5" fill="#E2E8F0">• 候选内注意力权重: α_f = softmax_C(q_S^T k_f / √d)</text>
    <text x="16" y="234" font-size="10.5" fill="#E2E8F0">• 候选碎片表征: h_C^F = ∑ α_f · v_f [G, 128]</text>

    <text x="16" y="260" font-size="11" font-weight="700" fill="#F8FAFC">【CandidateCompatibilityHead 打分】</text>
    <text x="16" y="278" font-size="10.5" fill="#E2E8F0">• 候选融合 MLP1: [h_C^F; zS] (256D) ➜ h_C (128D)</text>
    <text x="16" y="296" font-size="10.5" fill="#E2E8F0">• 标量打分 MLP2: [h_C; zS] (256D) ➜ q_C (标量)</text>

    <text x="16" y="322" font-size="11" font-weight="700" fill="#FBBF24">【空解释防御机制】</text>
    <text x="16" y="340" font-size="10.5" fill="#E2E8F0">• 若候选无有效碎片解释，强制 q_C = -inf</text>

    <line x1="16" y1="380" x2="344" y2="380" stroke="#92400E" stroke-width="1"/>
    <text x="16" y="398" font-size="11" font-weight="700" fill="#FDE68A">【输出】</text>
    <text x="64" y="398" font-size="11" font-weight="700" fill="#FBBF24">候选神经兼容性打分向量 q_C [G]</text>
  </g>

  <!-- Connectors in Middle Row -->
  <path d="M 400 570 L 440 570" stroke="#38BDF8" stroke-width="2" marker-end="url(#arrow)"/>
  <path d="M 760 570 L 800 570" stroke="#34D399" stroke-width="2" marker-end="url(#arrow-green)"/>
  <path d="M 1120 570 L 1160 570" stroke="#A78BFA" stroke-width="2" marker-end="url(#arrow-purple)"/>

  <!-- ========================================================================= -->
  <!-- ZONE 3: AGGREGATION & LATE FUSION (BOTTOM ROW) -->
  <!-- ========================================================================= -->

  <!-- MODULE 5: HardMax CSA Pooling -->
  <g transform="translate(80, 810)" filter="url(#shadow)">
    <rect width="680" height="210" rx="12" fill="url(#grad-rose)" stroke="#FB7185" stroke-width="1.5"/>
    <rect x="16" y="14" width="86" height="22" rx="4" fill="#E11D48"/>
    <text x="59" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">模块 05</text>
    <text x="110" y="30" font-size="13" font-weight="700" fill="#F8FAFC">CSA HardMax 聚合机制 (HardMaxCSAPooling)</text>
    <line x1="16" y1="46" x2="664" y2="46" stroke="#9F1239" stroke-width="1"/>

    <text x="16" y="68" font-size="11" font-weight="700" fill="#F8FAFC">【输入】</text>
    <text x="64" y="68" font-size="11" fill="#E2E8F0">q_C [G], graph_to_csa [G], candidate_uids [G], csa_keys=(class, subclass, adduct)</text>

    <text x="16" y="94" font-size="11" font-weight="700" fill="#F8FAFC">【核心聚合】</text>
    <text x="96" y="94" font-size="11" fill="#FFE4E6">δ_H = max_{C ∈ CSA_H} q_C</text>
    <text x="280" y="94" font-size="11" fill="#E2E8F0">(同 CSA 下多个链候选 HardMax 聚合，保留胜出候选)</text>
    
    <text x="16" y="118" font-size="11" font-weight="700" fill="#F8FAFC">【平局追踪】</text>
    <text x="96" y="118" font-size="11" fill="#FFE4E6">winning_cand_uid = candidate_uids[ argmax_{C ∈ CSA_H} q_C ]</text>
    <text x="490" y="118" font-size="11" fill="#E2E8F0">(确定性平局收集)</text>

    <text x="16" y="142" font-size="11" font-weight="700" fill="#F8FAFC">【空证据回退】</text>
    <text x="96" y="142" font-size="11" fill="#E2E8F0">若某 CSA 下全部候选无效：置 δ_H = 0，标记 csa_neural_valid = False (纯基线兜底)</text>

    <line x1="16" y1="160" x2="664" y2="160" stroke="#9F1239" stroke-width="1"/>
    <text x="16" y="184" font-size="11" font-weight="700" fill="#FFE4E6">【输出】</text>
    <text x="64" y="184" font-size="11" font-weight="700" fill="#FB7185">δ_H [num_csas]、winning_cand_uid [num_csas]、csa_neural_valid [num_csas]</text>
  </g>

  <!-- MODULE 6: Bounded Residual Late Fusion -->
  <g transform="translate(800, 810)" filter="url(#shadow)">
    <rect width="720" height="210" rx="12" fill="url(#grad-dark)" stroke="#38BDF8" stroke-width="1.5"/>
    <rect x="16" y="14" width="86" height="22" rx="4" fill="#0284C7"/>
    <text x="59" y="29" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">模块 06</text>
    <text x="110" y="30" font-size="13" font-weight="700" fill="#F8FAFC">有界残差晚期融合 (BoundedResidualLateFusion) 与 Listwise 损失</text>
    <line x1="16" y1="46" x2="704" y2="46" stroke="#334155" stroke-width="1"/>

    <text x="16" y="68" font-size="11" font-weight="700" fill="#F8FAFC">【输入】</text>
    <text x="64" y="68" font-size="11" fill="#E2E8F0">δ_H [num_csas], 规则基线 b_H [num_csas], 尺度标量 B = P99(|b_H|) (拟合自训练集)</text>

    <text x="16" y="94" font-size="11" font-weight="700" fill="#F8FAFC">【融合公式】</text>
    <text x="96" y="94" font-size="12" font-weight="700" fill="#38BDF8">s_H = (b_H / B) + A · tanh( u_H )</text>
    
    <text x="16" y="118" font-size="10.5" fill="#E2E8F0">• 基线缩放: b̄_H = b_H / B</text>
    <text x="210" y="118" font-size="10.5" fill="#E2E8F0">• 均值中心化: u_H = δ_H - mean_{valid}(δ_H)</text>
    <text x="490" y="118" font-size="10.5" fill="#E2E8F0">• 残差幅度: A = 0.5·σ(a_raw) ≤ 0.5</text>

    <text x="16" y="140" font-size="11" font-weight="700" fill="#F8FAFC">【Listwise 损失】</text>
    <text x="110" y="140" font-size="10.5" fill="#E2E8F0">L = [ log ∑ exp(s_H/T) - log ∑_{pos} exp(s_H/T) ] + 10⁻³ · mean(r_H²)</text>

    <line x1="16" y1="160" x2="704" y2="160" stroke="#334155" stroke-width="1"/>
    <text x="16" y="184" font-size="11" font-weight="700" fill="#93C5FD">【输出】</text>
    <text x="64" y="184" font-size="11" font-weight="700" fill="#38BDF8">最终 CSA 重排打分 s_H [num_csas]、残差 r_H [num_csas]、训练损失标量 Total Loss</text>
  </g>

  <!-- Connectors Bottom -->
  <path d="M 760 915 L 800 915" stroke="#FB7185" stroke-width="2" marker-end="url(#arrow-rose)"/>
  <path d="M 1340 780 L 1340 810" stroke="#FBBF24" stroke-width="2" marker-end="url(#arrow-amber)"/>
  <path d="M 240 780 L 240 810" stroke="#FB7185" stroke-width="2" marker-end="url(#arrow-rose)"/>

</svg>"""

    with open(output_path, "w", encoding="utf-8") as f:
        f.write(svg_content)
    print(f"Successfully generated standalone SVG vector graphic at: {output_path}")

if __name__ == "__main__":
    out_svg = Path("/data1/xiahy/software/rerank_system_architecture.svg")
    generate_svg(out_svg)

