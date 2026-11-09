import sys
from pathlib import Path
import cairosvg
import pptx
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN

OUTPUT_DIR = Path("/data1/xiahy/software")
ARTIFACT_DIR = Path("/data1/xiahy/.gemini/antigravity/brain/d86e58fa-148e-4991-b216-5a3f6832eff2")

def build_clean_svg() -> str:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1340 1120" width="1340" height="1120" style="background:#FFFFFF; font-family:'Helvetica Neue', Helvetica, Arial, sans-serif;">
  <defs>
    <!-- Precise Academic Markers -->
    <marker id="m-slate" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#475569"/>
    </marker>
    <marker id="m-blue" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#1D4ED8"/>
    </marker>
    <marker id="m-indigo" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#4338CA"/>
    </marker>
    <marker id="m-red" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#DC2626"/>
    </marker>
    <marker id="m-green" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#047857"/>
    </marker>
  </defs>

  <!-- Title Header -->
  <text x="30" y="26" font-size="14" font-weight="700" fill="#0F172A">Fig. 1 | End-to-end multi-stage physical-evidence and relational graph neural network framework for lipidomics.</text>

  <!-- ========================================================================= -->
  <!-- LEFT RAIL: CLEAN PIPELINE (NO BULLET POINTS, PURE CARDS)                  -->
  <!-- ========================================================================= -->
  <g transform="translate(30, 45)">
    <rect width="170" height="1050" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
    <rect x="0" y="0" width="170" height="28" rx="4" fill="#0F172A"/>
    <text x="85" y="18" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle" letter-spacing="0.5">MAIN PIPELINE</text>

    <!-- Stage 1 -->
    <g transform="translate(10, 40)">
      <rect width="150" height="60" rx="3" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1"/>
      <circle cx="16" cy="18" r="8" fill="#0F172A"/>
      <text x="16" y="22" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">1</text>
      <text x="32" y="21" font-size="10" font-weight="700" fill="#0F172A">Data Acquisition</text>
      <text x="14" y="44" font-size="8" fill="#64748B">Raw LC-MS/MS &amp; Peaks</text>
      <line x1="150" y1="30" x2="190" y2="30" stroke="#94A3B8" stroke-width="1" stroke-dasharray="3,3"/>
    </g>

    <line x1="85" y1="108" x2="85" y2="148" stroke="#64748B" stroke-width="1.5" marker-end="url(#m-slate)"/>

    <!-- Stage 2 -->
    <g transform="translate(10, 155)">
      <rect width="150" height="75" rx="3" fill="#FFFFFF" stroke="#1D4ED8" stroke-width="1"/>
      <circle cx="16" cy="18" r="8" fill="#1D4ED8"/>
      <text x="16" y="22" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">2</text>
      <text x="32" y="21" font-size="10" font-weight="700" fill="#1D4ED8">Rule Engine</text>
      <text x="14" y="44" font-size="8" fill="#475569">LipidExplorer (Numba JIT)</text>
      <rect x="10" y="52" width="130" height="16" rx="2" fill="#EFF6FF"/>
      <text x="75" y="64" font-size="7.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">Baseline score b_C</text>
      <line x1="150" y1="38" x2="190" y2="38" stroke="#94A3B8" stroke-width="1" stroke-dasharray="3,3"/>
    </g>

    <line x1="85" y1="238" x2="85" y2="288" stroke="#64748B" stroke-width="1.5" marker-end="url(#m-slate)"/>

    <!-- Stage 3 -->
    <g transform="translate(10, 295)">
      <rect width="150" height="75" rx="3" fill="#FFFFFF" stroke="#4338CA" stroke-width="1"/>
      <circle cx="16" cy="18" r="8" fill="#4338CA"/>
      <text x="16" y="22" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">3</text>
      <text x="32" y="21" font-size="10" font-weight="700" fill="#4338CA">Relational GNN</text>
      <text x="14" y="44" font-size="8" fill="#475569">Candidate-Local Graph</text>
      <rect x="10" y="52" width="130" height="16" rx="2" fill="#EEF2FF"/>
      <text x="75" y="64" font-size="7.5" font-weight="700" fill="#4338CA" text-anchor="middle">Residual s_C = f(b_C) + λ·r_C</text>
      <line x1="150" y1="38" x2="190" y2="38" stroke="#94A3B8" stroke-width="1" stroke-dasharray="3,3"/>
    </g>

    <line x1="85" y1="378" x2="85" y2="438" stroke="#64748B" stroke-width="1.5" marker-end="url(#m-slate)"/>

    <!-- Stage 4 -->
    <g transform="translate(10, 445)">
      <rect width="150" height="75" rx="3" fill="#FFFFFF" stroke="#D97706" stroke-width="1"/>
      <circle cx="16" cy="18" r="8" fill="#D97706"/>
      <text x="16" y="22" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">4</text>
      <text x="32" y="21" font-size="10" font-weight="700" fill="#D97706">Physical Court</text>
      <text x="14" y="44" font-size="8" fill="#475569">Universal Arbitrator</text>
      <rect x="10" y="52" width="130" height="16" rx="2" fill="#FEF3C7"/>
      <text x="75" y="64" font-size="7.5" font-weight="700" fill="#B45309" text-anchor="middle">Tier 1 &amp; Isobar Resolution</text>
      <line x1="150" y1="38" x2="190" y2="38" stroke="#94A3B8" stroke-width="1" stroke-dasharray="3,3"/>
    </g>

    <line x1="85" y1="528" x2="85" y2="588" stroke="#64748B" stroke-width="1.5" marker-end="url(#m-slate)"/>

    <!-- Stage 5 -->
    <g transform="translate(10, 595)">
      <rect width="150" height="75" rx="3" fill="#FFFFFF" stroke="#047857" stroke-width="1"/>
      <circle cx="16" cy="18" r="8" fill="#047857"/>
      <text x="16" y="22" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">5</text>
      <text x="32" y="21" font-size="10" font-weight="700" fill="#047857">LipidAgent</text>
      <text x="14" y="44" font-size="8" fill="#475569">Autonomous Verification</text>
      <rect x="10" y="52" width="130" height="16" rx="2" fill="#ECFDF5"/>
      <text x="75" y="64" font-size="7.5" font-weight="700" fill="#047857" text-anchor="middle">Grade A-D &amp; Mirror Plot</text>
    </g>
  </g>


  <!-- ========================================================================= -->
  <!-- RIGHT MAIN AREA: HIGHLY MODULARIZED PANELS a, b, c                        -->
  <!-- ========================================================================= -->

  <!-- ========================================================================= -->
  <!-- PANEL A: LipidExplorer (3 Directional Modular Steps)                      -->
  <!-- ========================================================================= -->
  <g transform="translate(220, 45)">
    <rect width="1090" height="270" rx="4" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1"/>
    
    <!-- Header -->
    <text x="16" y="22" font-size="13" font-weight="800" fill="#0F172A">a</text>
    <text x="32" y="22" font-size="11" font-weight="700" fill="#0F172A">LipidExplorer: In-silico fragmentation &amp; deterministic rule engine (Stage 1)</text>

    <!-- Module a1: Precursor Filtering & Chain Enum -->
    <g transform="translate(16, 36)">
      <rect width="325" height="220" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="325" height="22" rx="3" fill="#F1F5F9"/>
      <text x="10" y="15" font-size="8.5" font-weight="700" fill="#0F172A">Step 1: Precursor Filtering &amp; Chain Enum</text>

      <!-- Spectrum window schematic -->
      <g transform="translate(15, 32)">
        <rect width="295" height="70" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="14" font-size="7.5" font-weight="700" fill="#64748B">Precursor [M+H]+: m/z 760.5851</text>
        <!-- Peak line -->
        <line x1="147" y1="60" x2="147" y2="24" stroke="#1D4ED8" stroke-width="2"/>
        <circle cx="147" cy="24" r="3" fill="#1D4ED8"/>
        <!-- ±10 ppm window -->
        <rect x="127" y="30" width="40" height="30" fill="#DBEAFE" opacity="0.5"/>
        <line x1="127" y1="30" x2="167" y2="30" stroke="#1D4ED8" stroke-width="1"/>
        <text x="147" y="42" font-size="7.5" font-weight="700" fill="#1E40AF" text-anchor="middle">±10 ppm</text>
        <text x="235" y="55" font-size="7" font-weight="700" fill="#047857">Numba JIT: O(log N)</text>
      </g>

      <!-- 2D Combinatorial Grid -->
      <g transform="translate(15, 112)">
        <rect width="295" height="96" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="15" font-size="7.5" font-weight="700" fill="#0F172A">Dynamic Combinatorial Enumeration (8 ≤ C ≤ 30, 0 ≤ DB ≤ 8):</text>
        
        <!-- Grid Items -->
        <g transform="translate(10, 24)">
          <rect x="0" y="0" width="85" height="18" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="42" y="12" font-size="7.5" fill="#334155" text-anchor="middle">sn-1: 16:0</text>
          <rect x="92" y="0" width="85" height="18" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="134" y="12" font-size="7.5" fill="#334155" text-anchor="middle">sn-2: 18:1</text>
          <rect x="184" y="0" width="85" height="18" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="226" y="12" font-size="7.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">Δm = 1.2 ppm</text>

          <rect x="0" y="24" width="85" height="18" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="42" y="36" font-size="7.5" fill="#334155" text-anchor="middle">sn-1: 18:0</text>
          <rect x="92" y="24" width="85" height="18" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="134" y="36" font-size="7.5" fill="#334155" text-anchor="middle">sn-2: 16:1</text>
          <rect x="184" y="24" width="85" height="18" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="226" y="36" font-size="7.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">Δm = 1.8 ppm</text>

          <rect x="0" y="48" width="269" height="16" rx="2" fill="#F0FDF4"/>
          <text x="134" y="59" font-size="7" font-weight="700" fill="#047857" text-anchor="middle">99.65% Top-20 recall • >5,000 spectra/sec</text>
        </g>
      </g>
    </g>

    <!-- Flow Arrow -->
    <line x1="351" y1="146" x2="375" y2="146" stroke="#475569" stroke-width="1.5" marker-end="url(#m-slate)"/>

    <!-- Module a2: Molecular In-Silico Cleavage -->
    <g transform="translate(385, 36)">
      <rect width="345" height="220" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="345" height="22" rx="3" fill="#F1F5F9"/>
      <text x="10" y="15" font-size="8.5" font-weight="700" fill="#0F172A">Step 2: Molecular In-Silico Cleavage (libraryadd.xml)</text>

      <!-- Cleavage Diagram -->
      <g transform="translate(15, 32)">
        <rect width="315" height="176" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="16" font-size="7.5" font-weight="700" fill="#475569">Target Molecule: Phosphatidylcholine (PC 16:0_18:1)</text>

        <!-- Molecule Skeleton Drawing -->
        <g transform="translate(15, 26)">
          <!-- Glycerol Backbone -->
          <rect x="65" y="22" width="22" height="68" rx="2" fill="#E2E8F0" stroke="#94A3B8"/>
          <text x="76" y="58" font-size="7" font-weight="700" fill="#475569" text-anchor="middle" transform="rotate(-90 76 58)">Backbone</text>

          <!-- Headgroup C0 -->
          <line x1="87" y1="32" x2="130" y2="32" stroke="#1D4ED8" stroke-width="1.8"/>
          <rect x="130" y="20" width="145" height="24" rx="2" fill="#EFF6FF" stroke="#3B82F6"/>
          <text x="138" y="34" font-size="7.5" font-weight="700" fill="#1D4ED8">C0 Headgroup</text>
          <text x="215" y="34" font-size="7" fill="#1E40AF">m/z 184.0733</text>
          <!-- Scissor line -->
          <line x1="108" y1="16" x2="108" y2="48" stroke="#DC2626" stroke-width="1.2" stroke-dasharray="2,2"/>

          <!-- sn-1 Acyl C1 -->
          <line x1="87" y1="56" x2="130" y2="56" stroke="#D97706" stroke-width="1.8"/>
          <rect x="130" y="48" width="145" height="22" rx="2" fill="#FFFBEB" stroke="#F59E0B"/>
          <text x="138" y="62" font-size="7.5" font-weight="700" fill="#D97706">sn-1 Chain (16:0)</text>
          <text x="215" y="62" font-size="7" fill="#B45309">[R1COO]-</text>
          <line x1="108" y1="48" x2="108" y2="70" stroke="#DC2626" stroke-width="1.2" stroke-dasharray="2,2"/>

          <!-- sn-2 Acyl C1 -->
          <line x1="87" y1="78" x2="130" y2="78" stroke="#D97706" stroke-width="1.8"/>
          <rect x="130" y="74" width="145" height="22" rx="2" fill="#FFFBEB" stroke="#F59E0B"/>
          <text x="138" y="88" font-size="7.5" font-weight="700" fill="#D97706">sn-2 Chain (18:1)</text>
          <text x="215" y="88" font-size="7" fill="#B45309">[R2COO]-</text>
          <line x1="108" y1="70" x2="108" y2="92" stroke="#DC2626" stroke-width="1.2" stroke-dasharray="2,2"/>

          <!-- Neutral Loss bar -->
          <rect x="0" y="106" width="275" height="18" rx="2" fill="#F0FDF4" stroke="#86EFAC"/>
          <text x="137" y="118" font-size="7.2" font-weight="700" fill="#047857" text-anchor="middle">NL Mechanisms: -H2O, -CO2, -Phosphocholine (Neutral Losses)</text>
        </g>
        <text x="10" y="166" font-size="7" fill="#64748B">libraryadd.xml: 517 rules, 20 adducts, 10,089 theoretical ions</text>
      </g>
    </g>

    <!-- Flow Arrow -->
    <line x1="740" y1="146" x2="764" y2="146" stroke="#475569" stroke-width="1.5" marker-end="url(#m-slate)"/>

    <!-- Module a3: Baseline Score & Ordinary CSA Pool -->
    <g transform="translate(774, 36)">
      <rect width="300" height="220" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="300" height="22" rx="3" fill="#F1F5F9"/>
      <text x="10" y="15" font-size="8.5" font-weight="700" fill="#0F172A">Step 3: Baseline Score &amp; Ordinary CSA Pool</text>

      <g transform="translate(15, 32)">
        <!-- Formula Box -->
        <rect width="270" height="52" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="15" font-size="7" font-weight="700" fill="#475569">Continuous Baseline Scoring Function:</text>
        <text x="10" y="32" font-size="8" font-family="'Consolas', monospace" font-weight="700" fill="#1D4ED8">b_C = w_cl·S_cl + w_ch·S_ch + w_nl·S_nl</text>
        <text x="10" y="44" font-size="6.8" fill="#64748B">Physical lower bound: Prevents neural hallucinations</text>

        <!-- Candidate Pool Cluster -->
        <rect x="0" y="62" width="270" height="114" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="76" font-size="7.5" font-weight="700" fill="#0F172A">Ordinary CSA Candidate Pool (Sum: PC 34:1):</text>

        <g transform="translate(10, 84)">
          <rect x="0" y="0" width="140" height="18" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="70" y="12" font-size="7.2" fill="#334155" text-anchor="middle">Cand 1: PC 16:0_18:1</text>
          <rect x="145" y="0" width="105" height="18" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="197" y="12" font-size="7.2" font-family="'Consolas', monospace" font-weight="700" fill="#1D4ED8" text-anchor="middle">b_C = 0.82</text>

          <rect x="0" y="22" width="140" height="18" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="70" y="34" font-size="7.2" fill="#334155" text-anchor="middle">Cand 2: PC 18:0_16:1</text>
          <rect x="145" y="22" width="105" height="18" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="197" y="34" font-size="7.2" font-family="'Consolas', monospace" fill="#475569" text-anchor="middle">b_C = 0.65</text>

          <rect x="0" y="44" width="140" height="18" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="70" y="56" font-size="7.2" fill="#334155" text-anchor="middle">Cand 3: PC 14:0_20:1</text>
          <rect x="145" y="44" width="105" height="18" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="197" y="56" font-size="7.2" font-family="'Consolas', monospace" fill="#475569" text-anchor="middle">b_C = 0.41</text>
        </g>
        <text x="10" y="168" font-size="7" font-weight="700" fill="#1D4ED8">Deterministic contract handed over to Relational GNN</text>
      </g>
    </g>
  </g>


  <!-- ========================================================================= -->
  <!-- PANEL B: Relational GNN (4 Directional Modular Steps + Loss Banner)       -->
  <!-- ========================================================================= -->
  <g transform="translate(220, 330)">
    <rect width="1090" height="390" rx="4" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1"/>
    
    <!-- Header -->
    <text x="16" y="22" font-size="13" font-weight="800" fill="#0F172A">b</text>
    <text x="32" y="22" font-size="11" font-weight="700" fill="#0F172A">Relational GNN: Candidate-local heterogeneous graph &amp; residual reranker (Stage 2)</text>
    <rect x="880" y="8" width="170" height="20" rx="2" fill="#EEF2FF" stroke="#C7D2FE" stroke-width="0.8"/>
    <text x="965" y="22" font-size="8.5" font-weight="700" fill="#4338CA" text-anchor="middle">Residual s_C = f(b_C) + λ·r_C</text>

    <!-- Module b1: Candidate-Local Graph -->
    <g transform="translate(16, 36)">
      <rect width="250" height="300" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="250" height="22" rx="3" fill="#F1F5F9"/>
      <text x="8" y="15" font-size="8.5" font-weight="700" fill="#0F172A">1. P/F/R/C Local Graph</text>

      <!-- Graph Drawing -->
      <g transform="translate(12, 30)">
        <rect width="226" height="205" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        
        <!-- Candidate Root C -->
        <circle cx="113" cy="22" r="11" fill="#4338CA"/>
        <text x="113" y="26" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">C</text>
        <text x="113" y="40" font-size="6.5" fill="#4338CA" text-anchor="middle">Candidate Root</text>

        <!-- Fragment Nodes F1, F2 -->
        <circle cx="62" cy="72" r="9" fill="#1D4ED8"/>
        <text x="62" y="75" font-size="8" font-weight="700" fill="#FFFFFF" text-anchor="middle">F1</text>
        <circle cx="113" cy="72" r="9" fill="#1D4ED8"/>
        <text x="113" y="75" font-size="8" font-weight="700" fill="#FFFFFF" text-anchor="middle">F2</text>

        <!-- Chain Node R -->
        <rect x="156" y="63" width="18" height="18" rx="2" fill="#047857"/>
        <text x="165" y="75" font-size="8" font-weight="700" fill="#FFFFFF" text-anchor="middle">R</text>
        <text x="165" y="90" font-size="6.5" fill="#047857" text-anchor="middle">C16:0 / DB0</text>

        <!-- Experimental Peaks P1, P2 -->
        <circle cx="62" cy="132" r="9" fill="#DC2626"/>
        <text x="62" y="135" font-size="7.5" font-weight="700" fill="#FFFFFF" text-anchor="middle">P1</text>
        <circle cx="113" cy="132" r="9" fill="#DC2626"/>
        <text x="113" y="135" font-size="7.5" font-weight="700" fill="#FFFFFF" text-anchor="middle">P2</text>

        <!-- Graph Edges -->
        <line x1="105" y1="28" x2="70" y2="64" stroke="#4338CA" stroke-width="1.2"/>
        <line x1="113" y1="33" x2="113" y2="63" stroke="#4338CA" stroke-width="1.2"/>
        <line x1="121" y1="28" x2="156" y2="65" stroke="#4338CA" stroke-width="1.2"/>
        <line x1="122" y1="72" x2="156" y2="72" stroke="#047857" stroke-width="1.2" stroke-dasharray="2,2"/>
        <line x1="62" y1="81" x2="62" y2="123" stroke="#DC2626" stroke-width="1.5"/>
        <line x1="113" y1="81" x2="113" y2="123" stroke="#DC2626" stroke-width="1.5"/>

        <!-- Legend box -->
        <rect x="8" y="156" width="210" height="40" rx="2" fill="#F8FAFC" stroke="#E2E8F0"/>
        <text x="14" y="169" font-size="6.8" font-weight="700" fill="#0F172A">6 Relations: <tspan fill="#DC2626">MATCH</tspan>, <tspan fill="#1D4ED8">PARENT</tspan>, <tspan fill="#047857">USES_CHAIN</tspan></text>
        <text x="14" y="184" font-size="6.8" font-weight="700" fill="#4338CA">Isolation: Cross-candidate edges = 0</text>
      </g>
      <text x="12" y="254" font-size="7.2" font-weight="700" fill="#047857">• P node: sliced from Hpeak [Np, 128]</text>
      <text x="12" y="268" font-size="7.2" fill="#334155">• R node: encoded C, DB, Oxygen, bond</text>
      <text x="12" y="282" font-size="7.2" font-weight="700" fill="#1D4ED8">Zero cross-candidate information leakage</text>
    </g>

    <!-- Flow Arrow -->
    <line x1="274" y1="180" x2="292" y2="180" stroke="#475569" stroke-width="1.2" marker-end="url(#m-slate)"/>

    <!-- Module b2: Spectrum Transformer & FiLM -->
    <g transform="translate(300, 36)">
      <rect width="250" height="300" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="250" height="22" rx="3" fill="#F1F5F9"/>
      <text x="8" y="15" font-size="8.5" font-weight="700" fill="#0F172A">2. Spectrum Transformer &amp; FiLM</text>

      <!-- Transformer & FiLM Diagram -->
      <g transform="translate(10, 30)">
        <rect width="230" height="92" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="8" y="14" font-size="7.2" font-weight="700" fill="#475569">Permutation-Equivariant Spectrum Encoder:</text>
        
        <!-- Sticks to Transformer -->
        <g transform="translate(10, 24)">
          <line x1="0" y1="35" x2="85" y2="35" stroke="#64748B" stroke-width="1"/>
          <line x1="15" y1="35" x2="15" y2="12" stroke="#DC2626" stroke-width="1.5"/>
          <line x1="35" y1="35" x2="35" y2="5" stroke="#DC2626" stroke-width="1.5"/>
          <line x1="60" y1="35" x2="60" y2="18" stroke="#DC2626" stroke-width="1.5"/>
          <text x="42" y="46" font-size="6.5" fill="#64748B" text-anchor="middle">Peaks</text>
        </g>
        <line x1="102" y1="42" x2="120" y2="42" stroke="#475569" stroke-width="1.2" marker-end="url(#m-slate)"/>
        
        <rect x="125" y="24" width="95" height="36" rx="2" fill="#EEF2FF" stroke="#6366F1"/>
        <text x="172" y="39" font-size="7.5" font-weight="700" fill="#4338CA" text-anchor="middle">Transformer</text>
        <text x="172" y="51" font-size="6.5" fill="#4338CA" text-anchor="middle">zS [128] &amp; Hpeak</text>
        <text x="8" y="78" font-size="7" font-weight="700" fill="#047857">Permutation-invariant spectrum probe zS</text>
      </g>

      <!-- FiLM Equation -->
      <g transform="translate(10, 132)">
        <rect width="230" height="103" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="8" y="15" font-size="7.2" font-weight="700" fill="#4338CA">FiLM Spectrum Feature Modulation:</text>
        <rect x="8" y="24" width="214" height="26" rx="2" fill="#F8FAFC" stroke="#E2E8F0"/>
        <text x="115" y="40" font-size="7.2" font-family="'Consolas', monospace" font-weight="700" fill="#0F172A" text-anchor="middle">h_tilde = (1+0.1·tanh(γ))·LN(h) + β</text>
        <text x="8" y="62" font-size="6.8" fill="#64748B">where (γ, β) = MLP(zS) conditions graph</text>
        
        <text x="8" y="78" font-size="7.2" font-weight="700" fill="#1D4ED8">4-Head Relational Attention:</text>
        <text x="8" y="92" font-size="6.8" font-family="'Consolas', monospace" fill="#475569">α_uv = softmax( Q_v^T (K_u + K_rel + W_e e_uv) / √d )</text>
      </g>
      <text x="10" y="254" font-size="7.2" fill="#334155">• 3-Layer Pre-LN GNN with residuals</text>
      <text x="10" y="268" font-size="7.2" fill="#334155">• Updates deep fragment embeddings HF</text>
      <text x="10" y="282" font-size="7.2" font-weight="700" fill="#4338CA">Incorporate global spectrum into local graph</text>
    </g>

    <!-- Flow Arrow -->
    <line x1="558" y1="180" x2="576" y2="180" stroke="#475569" stroke-width="1.2" marker-end="url(#m-slate)"/>

    <!-- Module b3: Dual-Branch Pooling (Chimeric Penalty) -->
    <g transform="translate(584, 36)">
      <rect width="245" height="300" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="245" height="22" rx="3" fill="#F1F5F9"/>
      <text x="8" y="15" font-size="8.5" font-weight="700" fill="#0F172A">3. Dual-Branch Attention Pooling</text>

      <!-- Spectrum plot showing chimeric peak -->
      <g transform="translate(10, 30)">
        <rect width="225" height="205" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        
        <g transform="translate(10, 16)">
          <line x1="0" y1="70" x2="205" y2="70" stroke="#64748B" stroke-width="1"/>
          <!-- Matched fragments (Blue) -->
          <line x1="30" y1="70" x2="30" y2="40" stroke="#1D4ED8" stroke-width="2"/>
          <text x="30" y="36" font-size="6.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">C0</text>
          <line x1="75" y1="70" x2="75" y2="48" stroke="#1D4ED8" stroke-width="2"/>
          <text x="75" y="44" font-size="6.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">C1</text>

          <!-- 100% Unexplained Chimeric Base Peak (Red) -->
          <line x1="145" y1="70" x2="145" y2="15" stroke="#DC2626" stroke-width="3"/>
          <rect x="110" y="2" width="70" height="12" rx="2" fill="#FEF2F2" stroke="#DC2626" stroke-width="0.8"/>
          <text x="145" y="10" font-size="6.5" font-weight="700" fill="#991B1B" text-anchor="middle">100% Base Peak</text>
          
          <!-- Callout -->
          <path d="M 175 25 L 152 25" stroke="#DC2626" stroke-width="1.2" marker-end="url(#m-red)"/>
          <text x="160" y="38" font-size="6.5" font-weight="700" fill="#DC2626">72% attention focus</text>
          <text x="160" y="48" font-size="6.5" fill="#DC2626">on missing base peak!</text>
        </g>

        <!-- Two Branches -->
        <rect x="8" y="96" width="100" height="42" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
        <text x="58" y="110" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">Branch 1: h_C^F</text>
        <text x="58" y="122" font-size="6.5" fill="#1E40AF" text-anchor="middle">Explained Fragments</text>
        <text x="58" y="132" font-size="6.5" font-family="'Consolas', monospace" fill="#1D4ED8" text-anchor="middle">∑ α_f · V_f</text>

        <rect x="117" y="96" width="100" height="42" rx="2" fill="#FEF2F2" stroke="#FECACA"/>
        <text x="167" y="110" font-size="7" font-weight="700" fill="#DC2626" text-anchor="middle">Branch 2: z_unexp</text>
        <text x="167" y="122" font-size="6.5" fill="#991B1B" text-anchor="middle">Unexplained Peaks</text>
        <text x="167" y="132" font-size="6.5" font-weight="700" fill="#DC2626" text-anchor="middle">Heavily penalizes</text>

        <!-- Head equation -->
        <rect x="8" y="148" width="209" height="44" rx="2" fill="#F8FAFC" stroke="#E2E8F0"/>
        <text x="112" y="164" font-size="7.5" font-family="'Consolas', monospace" font-weight="700" fill="#0F172A" text-anchor="middle">q_C = MLP([h_C^F ; zS ; z_unexp])</text>
        <text x="112" y="180" font-size="6.8" fill="#475569" text-anchor="middle">Masked to -inf if candidate explains zero peaks</text>
      </g>
      <text x="10" y="254" font-size="7.2" font-weight="700" fill="#DC2626">• Penalizes chimeric false positives</text>
      <text x="10" y="268" font-size="7.2" fill="#334155">• Proven on gold-standard NIST chimeras</text>
      <text x="10" y="282" font-size="7.2" font-weight="700" fill="#047857">Solves co-isolated precursor illusion</text>
    </g>

    <!-- Flow Arrow -->
    <line x1="837" y1="180" x2="855" y2="180" stroke="#475569" stroke-width="1.2" marker-end="url(#m-slate)"/>

    <!-- Module b4: Monotonic Fusion & CSA Pooling -->
    <g transform="translate(863, 36)">
      <rect width="210" height="300" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="210" height="22" rx="3" fill="#F1F5F9"/>
      <text x="8" y="15" font-size="8.5" font-weight="700" fill="#0F172A">4. Candidate Fusion &amp; Annealed LSE</text>

      <!-- Comparison Diagram -->
      <g transform="translate(10, 30)">
        <rect width="190" height="205" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        
        <!-- Frankenstein Box -->
        <rect x="8" y="8" width="174" height="44" rx="2" fill="#FEF2F2" stroke="#FCA5A5"/>
        <text x="12" y="20" font-size="6.8" font-weight="800" fill="#991B1B">✗ AVOID FRANKENSTEIN CSA:</text>
        <text x="12" y="32" font-size="6.5" fill="#7F1D1D">Maxing across CSA creates hybrid</text>
        <text x="12" y="42" font-size="6.5" fill="#7F1D1D">score borrowing across non-existent molecules</text>

        <!-- Monotonic Fusion Box -->
        <rect x="8" y="58" width="174" height="66" rx="2" fill="#EFF6FF" stroke="#93C5FD"/>
        <text x="12" y="72" font-size="7" font-weight="800" fill="#1D4ED8">✓ CANDIDATE-LEVEL FUSION:</text>
        <text x="12" y="86" font-size="7.5" font-family="'Consolas', monospace" font-weight="700" fill="#0F172A">s_C = f(b_C) + λ·tanh(q_C - mean(q))</text>
        <text x="12" y="100" font-size="6.5" fill="#1E40AF">Each candidate scores its OWN rule + neural</text>
        <text x="12" y="112" font-size="6.5" font-weight="700" fill="#047857">Guarantees consistent physical hypothesis</text>

        <!-- Annealed LSE -->
        <rect x="8" y="130" width="174" height="66" rx="2" fill="#F8FAFC" stroke="#E2E8F0"/>
        <text x="12" y="144" font-size="7" font-weight="700" fill="#0F172A">CSA Pooling Schedule:</text>
        <text x="12" y="158" font-size="6.8" fill="#334155"><tspan font-weight="700">Train</tspan>: S_H = τ·log ∑ exp(s_C/τ) (τ: 1.0 ➜ 0.2)</text>
        <text x="12" y="170" font-size="6.8" font-weight="700" fill="#047857">  Eliminates 80% gradient starvation!</text>
        <text x="12" y="184" font-size="6.8" fill="#334155"><tspan font-weight="700">Inference</tspan>: S_H = max(s_C), argmax winner</text>
      </g>
      <text x="10" y="254" font-size="7.2" font-weight="700" fill="#047857">• All chain candidates receive gradient</text>
      <text x="10" y="268" font-size="7.2" fill="#334155">• Monotonic respect for strong rule scores</text>
      <text x="10" y="282" font-size="7.2" font-weight="700" fill="#1D4ED8">Breaks deadlocked isomeric ties</text>
    </g>

    <!-- Bottom Loss Banner -->
    <g transform="translate(16, 344)">
      <rect width="1058" height="34" rx="2" fill="#EEF2FF" stroke="#C7D2FE"/>
      <text x="270" y="21" font-size="8.8" font-family="'Consolas', monospace" font-weight="700" fill="#3730A3" text-anchor="middle">L = [log ∑ exp(S_H/T) - log ∑_pos exp(S_H/T)] + 10^-2·‖λ‖_2^2 + L_unexp</text>
      <text x="780" y="21" font-size="8" font-weight="700" fill="#4338CA" text-anchor="middle">Jointly optimize spectrum representation, candidate ranking, and chimeric penalization</text>
    </g>
  </g>


  <!-- ========================================================================= -->
  <!-- PANEL C: Universal Arbitrator (3 Directional Modular Steps)               -->
  <!-- ========================================================================= -->
  <g transform="translate(220, 735)">
    <rect width="1090" height="360" rx="4" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1"/>
    
    <!-- Header -->
    <text x="16" y="22" font-size="13" font-weight="800" fill="#0F172A">c</text>
    <text x="32" y="22" font-size="11" font-weight="700" fill="#0F172A">Universal physical evidence arbitration court: Conflict resolution &amp; conservative delivery (Stage 3)</text>
    <rect x="880" y="8" width="170" height="20" rx="2" fill="#FEF3C7" stroke="#FDE68A" stroke-width="0.8"/>
    <text x="965" y="22" font-size="8.5" font-weight="700" fill="#B45309" text-anchor="middle">Constitutional Evidence Audit</text>

    <!-- Module c1: 10 Specialist Courts & Physical Dossier -->
    <g transform="translate(16, 36)">
      <rect width="325" height="310" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="325" height="22" rx="3" fill="#F1F5F9"/>
      <text x="10" y="15" font-size="8.5" font-weight="700" fill="#0F172A">Step 1: 10 Specialist Courts &amp; Physical Dossier</text>

      <!-- 10 Class Badges Grid -->
      <g transform="translate(15, 30)">
        <rect width="295" height="70" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="14" font-size="7.5" font-weight="700" fill="#475569">10 Dispatched Specialist Domain Courts:</text>
        
        <g transform="translate(8, 22)">
          <rect x="0" y="0" width="50" height="18" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="25" y="12" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">PC / SM</text>
          <rect x="55" y="0" width="50" height="18" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="80" y="12" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">PE / PS</text>
          <rect x="110" y="0" width="50" height="18" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="135" y="12" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">Acidic-PL</text>
          <rect x="165" y="0" width="50" height="18" rx="2" fill="#FFFBEB" stroke="#FDE68A"/>
          <text x="190" y="12" font-size="7" font-weight="700" fill="#D97706" text-anchor="middle">Ceramide</text>
          <rect x="220" y="0" width="55" height="18" rx="2" fill="#FFFBEB" stroke="#FDE68A"/>
          <text x="247" y="12" font-size="7" font-weight="700" fill="#D97706" text-anchor="middle">TG / DG</text>

          <rect x="0" y="22" width="50" height="18" rx="2" fill="#F0FDF4" stroke="#BBF7D0"/>
          <text x="25" y="34" font-size="7" font-weight="700" fill="#047857" text-anchor="middle">Glycolipid</text>
          <rect x="55" y="22" width="50" height="18" rx="2" fill="#F0FDF4" stroke="#BBF7D0"/>
          <text x="80" y="34" font-size="7" font-weight="700" fill="#047857" text-anchor="middle">Fatty Acyl</text>
          <rect x="110" y="22" width="50" height="18" rx="2" fill="#F0FDF4" stroke="#BBF7D0"/>
          <text x="135" y="34" font-size="7" font-weight="700" fill="#047857" text-anchor="middle">Carnitine</text>
          <rect x="165" y="22" width="50" height="18" rx="2" fill="#FDF2F8" stroke="#FBCFE8"/>
          <text x="190" y="34" font-size="7" font-weight="700" fill="#BE185D" text-anchor="middle">Sterols</text>
          <rect x="220" y="22" width="55" height="18" rx="2" fill="#FDF2F8" stroke="#FBCFE8"/>
          <text x="247" y="34" font-size="7" font-weight="700" fill="#BE185D" text-anchor="middle">Oxylipins</text>
        </g>
      </g>

      <!-- 4 Pillars Checklist -->
      <g transform="translate(15, 110)">
        <rect width="295" height="150" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="18" font-size="7.5" font-weight="700" fill="#0F172A">Four Pillars of Physical Evidence Audit:</text>

        <g transform="translate(10, 26)">
          <circle cx="10" cy="10" r="7" fill="#047857"/>
          <text x="10" y="13" font-size="7" font-weight="700" fill="#FFFFFF" text-anchor="middle">✓</text>
          <text x="25" y="13" font-size="7.2" font-weight="700" fill="#334155">1. Headgroup Diagnostic Ion Match (Δm &lt; 5 ppm)</text>

          <circle cx="10" cy="34" r="7" fill="#047857"/>
          <text x="10" y="37" font-size="7" font-weight="700" fill="#FFFFFF" text-anchor="middle">✓</text>
          <text x="25" y="37" font-size="7.2" font-weight="700" fill="#334155">2. Dual Carboxylate Anions: [R1COO]-, [R2COO]-</text>

          <circle cx="10" cy="58" r="7" fill="#047857"/>
          <text x="10" y="61" font-size="7" font-weight="700" fill="#FFFFFF" text-anchor="middle">✓</text>
          <text x="25" y="61" font-size="7.2" font-weight="700" fill="#334155">3. Closed Mass Balance: M_precursor = Head + R1 + R2</text>

          <circle cx="10" cy="82" r="7" fill="#047857"/>
          <text x="10" y="85" font-size="7" font-weight="700" fill="#FFFFFF" text-anchor="middle">✓</text>
          <text x="25" y="85" font-size="7.2" font-weight="700" fill="#334155">4. Matched Spectral Energy Fraction (E_exp / E_total)</text>

          <rect x="0" y="100" width="275" height="18" rx="2" fill="#ECFDF5"/>
          <text x="137" y="112" font-size="7" font-weight="700" fill="#047857" text-anchor="middle">Physical Dossier: Complete &amp; Closed (Tier 1 Verified)</text>
        </g>
      </g>
      <text x="15" y="280" font-size="7.2" fill="#475569">• Full coverage across all 534 subclasses</text>
      <text x="15" y="296" font-size="7.2" font-weight="700" fill="#047857">Rejects candidates violating chemical mass conservation</text>
    </g>

    <!-- Flow Arrow -->
    <line x1="351" y1="190" x2="375" y2="190" stroke="#475569" stroke-width="1.5" marker-end="url(#m-slate)"/>

    <!-- Module c2: Constitutional Laws & Isobar Court -->
    <g transform="translate(385, 36)">
      <rect width="345" height="310" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="345" height="22" rx="3" fill="#F1F5F9"/>
      <text x="10" y="15" font-size="8.5" font-weight="700" fill="#0F172A">Step 2: Constitutional Laws &amp; Isobar Court</text>

      <!-- Rule 1: Tier 1 Protection Law -->
      <g transform="translate(15, 30)">
        <rect width="315" height="110" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <rect x="8" y="8" width="299" height="18" rx="2" fill="#FEF2F2" stroke="#FCA5A5"/>
        <text x="157" y="20" font-size="7.5" font-weight="800" fill="#991B1B" text-anchor="middle">CONSTITUTIONAL RULE 1: TIER 1 PHYSICAL DEFENSE</text>

        <!-- Balance Scale Schematic -->
        <g transform="translate(15, 36)">
          <text x="0" y="12" font-size="7.5" font-weight="700" fill="#047857">Tier 1 Candidate (Both Chains + Closed Mass)</text>
          <text x="140" y="35" font-size="14" font-weight="800" fill="#DC2626" text-anchor="middle">></text>
          <rect x="155" y="24" width="130" height="22" rx="2" fill="#F8FAFC" stroke="#CBD5E1"/>
          <text x="220" y="38" font-size="7" fill="#64748B" text-anchor="middle">Tier 3/4 (Single/No chain)</text>
          
          <rect x="0" y="24" width="130" height="22" rx="2" fill="#ECFDF5" stroke="#A7F3D0"/>
          <text x="65" y="38" font-size="7.2" font-weight="700" fill="#047857" text-anchor="middle">Unshakable Ground Truth</text>
          <text x="0" y="60" font-size="6.8" font-weight="700" fill="#B91C1C">CANNOT be overthrown even if neural score is slightly higher!</text>
        </g>
      </g>

      <!-- Rule 2: 0.0000 Da Isobar Court -->
      <g transform="translate(15, 148)">
        <rect width="315" height="152" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="16" font-size="7.8" font-weight="800" fill="#0F172A">RULE 2: 0.0000 Da ISOBAR HEADGROUP COURT</text>
        <text x="10" y="30" font-size="7" fill="#475569">Resolves exact identical formula (C41 H81 N O8 P, Δm = 0.0000 Da):</text>

        <g transform="translate(10, 38)">
          <rect x="0" y="0" width="140" height="52" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="10" y="14" font-size="7.2" font-weight="700" fill="#1D4ED8">Candidate A: PE 38:4 [M-H]-</text>
          <text x="10" y="28" font-size="6.8" fill="#334155">• Exact mass: 738.5654 Da</text>
          <text x="10" y="42" font-size="6.8" font-weight="700" fill="#1E40AF">Headgroup: m/z 140.012 [✓]</text>

          <rect x="150" y="0" width="140" height="52" rx="2" fill="#FFFBEB" stroke="#FDE68A"/>
          <text x="160" y="14" font-size="7.2" font-weight="700" fill="#D97706">Candidate B: PC 35:4 [M-CH3]-</text>
          <text x="160" y="28" font-size="6.8" fill="#334155">• Exact mass: 738.5654 Da</text>
          <text x="160" y="42" font-size="6.8" font-weight="700" fill="#B45309">Headgroup: m/z 168.043 [✗]</text>

          <!-- Verdict -->
          <rect x="0" y="60" width="290" height="22" rx="2" fill="#F0FDF4" stroke="#86EFAC"/>
          <text x="145" y="74" font-size="7.2" font-weight="800" fill="#047857" text-anchor="middle">Verdict: Definitive PE 38:4 (100% headgroup proof)</text>
        </g>
        <text x="10" y="140" font-size="7" fill="#475569">Also resolves PG vs. BMP/LBPA via backbone cleavages</text>
      </g>
    </g>

    <!-- Flow Arrow -->
    <line x1="740" y1="190" x2="764" y2="190" stroke="#475569" stroke-width="1.5" marker-end="url(#m-slate)"/>

    <!-- Module c3: LIPID MAPS Shorthand & Delivery -->
    <g transform="translate(774, 36)">
      <rect width="300" height="310" rx="3" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <rect x="0" y="0" width="300" height="22" rx="3" fill="#F1F5F9"/>
      <text x="10" y="15" font-size="8.5" font-weight="700" fill="#0F172A">Step 3: LIPID MAPS Shorthand &amp; Delivery</text>

      <!-- sn-Position Decision Tree -->
      <g transform="translate(15, 30)">
        <rect width="270" height="110" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="16" font-size="7.8" font-weight="800" fill="#0F172A">Zero sn-Over-Annotation Decision Tree:</text>

        <g transform="translate(10, 26)">
          <rect x="75" y="0" width="120" height="18" rx="2" fill="#F8FAFC" stroke="#CBD5E1"/>
          <text x="135" y="12" font-size="7" font-weight="700" fill="#0F172A" text-anchor="middle">MS2 Intensity Ratio Test</text>

          <line x1="105" y1="18" x2="45" y2="36" stroke="#475569" stroke-width="1"/>
          <line x1="165" y1="18" x2="215" y2="36" stroke="#475569" stroke-width="1"/>

          <!-- Branch 1: sn resolved -->
          <rect x="0" y="36" width="95" height="28" rx="2" fill="#ECFDF5" stroke="#86EFAC"/>
          <text x="47" y="48" font-size="6.8" font-weight="700" fill="#047857" text-anchor="middle">Ratio &gt; 2.5 (sn resolved)</text>
          <text x="47" y="59" font-size="7.2" font-weight="800" fill="#065F46" text-anchor="middle">PC 16:0/18:1 (sn1/sn2)</text>

          <!-- Branch 2: species fold -->
          <rect x="165" y="36" width="95" height="28" rx="2" fill="#FFFBEB" stroke="#FDE68A"/>
          <text x="212" y="48" font-size="6.8" font-weight="700" fill="#D97706" text-anchor="middle">Ratio ≈ 1 (co-eluting)</text>
          <text x="212" y="59" font-size="7.2" font-weight="800" fill="#B45309" text-anchor="middle">PC 34:1 (Species fold)</text>

          <text x="135" y="78" font-size="6.8" font-weight="700" fill="#047857" text-anchor="middle">LIPID MAPS 2020 Standardization</text>
        </g>
      </g>

      <!-- MS2 Mirror Plot & Badges -->
      <g transform="translate(15, 148)">
        <rect width="270" height="152" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="10" y="16" font-size="7.8" font-weight="800" fill="#0F172A">Autonomous Dossier &amp; Mirror Alignment:</text>

        <!-- Mirror drawing -->
        <g transform="translate(10, 24)">
          <line x1="0" y1="35" x2="250" y2="35" stroke="#64748B" stroke-width="1"/>
          <!-- Exp -->
          <line x1="45" y1="35" x2="45" y2="12" stroke="#1D4ED8" stroke-width="1.8"/>
          <line x1="110" y1="35" x2="110" y2="4" stroke="#1D4ED8" stroke-width="1.8"/>
          <line x1="180" y1="35" x2="180" y2="18" stroke="#1D4ED8" stroke-width="1.8"/>
          <text x="10" y="16" font-size="6.5" font-weight="700" fill="#1D4ED8">Exp</text>

          <!-- Theo -->
          <line x1="45" y1="35" x2="45" y2="58" stroke="#D97706" stroke-width="1.8"/>
          <line x1="110" y1="35" x2="110" y2="66" stroke="#D97706" stroke-width="1.8"/>
          <line x1="180" y1="35" x2="180" y2="52" stroke="#D97706" stroke-width="1.8"/>
          <text x="10" y="58" font-size="6.5" font-weight="700" fill="#D97706">Theo</text>

          <text x="215" y="38" font-size="7" font-weight="700" fill="#047857">Cos: 0.984</text>
        </g>

        <!-- 4 Badges -->
        <g transform="translate(10, 100)">
          <rect x="0" y="0" width="56" height="20" rx="2" fill="#ECFDF5" stroke="#86EFAC"/>
          <text x="28" y="13" font-size="7.5" font-weight="800" fill="#065F46" text-anchor="middle">Grade A</text>
          
          <rect x="64" y="0" width="56" height="20" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="92" y="13" font-size="7.5" font-weight="800" fill="#1E40AF" text-anchor="middle">Grade B</text>

          <rect x="128" y="0" width="56" height="20" rx="2" fill="#FFFBEB" stroke="#FDE68A"/>
          <text x="156" y="13" font-size="7.5" font-weight="800" fill="#B45309" text-anchor="middle">Grade C</text>

          <rect x="192" y="0" width="56" height="20" rx="2" fill="#FEF2F2" stroke="#FECACA"/>
          <text x="220" y="13" font-size="7.5" font-weight="800" fill="#991B1B" text-anchor="middle">Grade D</text>
        </g>
        <text x="10" y="140" font-size="7" font-weight="700" fill="#047857">Verifiable JSON claim dossier delivered for LipidAgent</text>
      </g>
    </g>
  </g>

</svg>"""
    return svg

def render_png(svg_path: Path, png_path: Path):
    cairosvg.svg2png(url=str(svg_path), write_to=str(png_path), scale=2.5)
    print(f"Rendered super-clean publication PNG at: {png_path}")

def build_clean_pptx(output_path: Path):
    prs = pptx.Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank_layout = prs.slide_layouts[6]

    BG_WHITE = RGBColor(255, 255, 255)
    CARD_BG = RGBColor(248, 250, 252)
    BORDER_LIGHT = RGBColor(226, 232, 240)
    TEXT_MAIN = RGBColor(15, 23, 42)
    TEXT_SUB = RGBColor(51, 65, 85)
    TEXT_MUTED = RGBColor(100, 116, 139)

    BLUE_PRI = RGBColor(29, 78, 216)
    BLUE_LIGHT = RGBColor(239, 246, 255)
    BLUE_BORDER = RGBColor(191, 219, 254)

    INDIGO_PRI = RGBColor(67, 56, 202)
    AMBER_PRI = RGBColor(217, 119, 6)
    GREEN_PRI = RGBColor(4, 120, 87)

    FONT_TITLE = "Helvetica"
    FONT_BODY = "Arial"

    s1 = prs.slides.add_slide(blank_layout)

    # Master Header Banner
    h_box = s1.shapes.add_textbox(Inches(0.5), Inches(0.2), Inches(12.333), Inches(0.45))
    tf_h = h_box.text_frame
    tf_h.word_wrap = True
    p_h = tf_h.paragraphs[0]
    p_h.text = "Fig. 1 | End-to-end multi-stage physical-evidence and relational graph neural network framework for lipidomics."
    p_h.font.name = FONT_TITLE
    p_h.font.size = Pt(12)
    p_h.font.bold = True
    p_h.font.color.rgb = TEXT_MAIN

    # Left Rail: Main Pipeline (Zero bullet points, pure stages)
    rail_left = Inches(0.5)
    rail_w = Inches(2.1)
    rail_top = Inches(0.7)
    rail_h = Inches(6.5)

    rail_box = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, rail_left, rail_top, rail_w, rail_h)
    rail_box.fill.solid()
    rail_box.fill.fore_color.rgb = CARD_BG
    rail_box.line.color.rgb = BORDER_LIGHT
    rail_box.line.width = Pt(1.2)

    r_hdr = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, rail_left, rail_top, rail_w, Inches(0.35))
    r_hdr.fill.solid()
    r_hdr.fill.fore_color.rgb = RGBColor(30, 41, 59)
    r_hdr.line.color.rgb = RGBColor(30, 41, 59)
    tf_rh = r_hdr.text_frame
    p = tf_rh.paragraphs[0]
    p.text = "MAIN WORKFLOW PIPELINE"
    p.font.name = FONT_TITLE
    p.font.size = Pt(8.5)
    p.font.bold = True
    p.font.color.rgb = BG_WHITE
    p.alignment = PP_ALIGN.CENTER

    steps_data = [
        ("1", "Data Acquisition", "Raw LC-MS/MS & Spectra", Inches(1.15), Inches(0.85)),
        ("2", "Rule Engine", "LipidExplorer (Numba JIT)", Inches(2.15), Inches(0.95)),
        ("3", "Relational GNN", "Candidate-Local Reranker", Inches(3.25), Inches(0.95)),
        ("4", "Physical Court", "Universal Arbitrator", Inches(4.35), Inches(0.95)),
        ("5", "LipidAgent", "Autonomous Audit & Delivery", Inches(5.45), Inches(0.85))
    ]

    for num_s, title_s, sub_s, top_s, h_s in steps_data:
        box_st = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, rail_left + Inches(0.1), top_s, rail_w - Inches(0.2), h_s)
        box_st.fill.solid()
        box_st.fill.fore_color.rgb = BG_WHITE
        box_st.line.color.rgb = BLUE_BORDER
        box_st.line.width = Pt(1)

        tf = box_st.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.08)

        p = tf.paragraphs[0]
        p.text = f"{num_s}  {title_s}"
        p.font.name = FONT_TITLE
        p.font.size = Pt(9)
        p.font.bold = True
        p.font.color.rgb = BLUE_PRI
        p.space_after = Pt(2)

        p2 = tf.add_paragraph()
        p2.text = sub_s
        p2.font.name = FONT_BODY
        p2.font.size = Pt(7.5)
        p2.font.color.rgb = TEXT_MUTED

    # Right Content Area (3 Modular Panels)
    r_left = Inches(2.8)
    r_w = Inches(10.033)

    # Panel a: LipidExplorer
    pa_top = Inches(0.7)
    pa_h = Inches(1.9)
    box_a = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, r_left, pa_top, r_w, pa_h)
    box_a.fill.solid()
    box_a.fill.fore_color.rgb = BG_WHITE
    box_a.line.color.rgb = BORDER_LIGHT
    box_a.line.width = Pt(1)

    tf_a = box_a.text_frame
    tf_a.word_wrap = True
    tf_a.margin_left = tf_a.margin_right = tf_a.margin_top = Inches(0.08)
    p = tf_a.paragraphs[0]
    p.text = "a  LipidExplorer: In-silico fragmentation & deterministic rule engine (Stage 1)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(9.5)
    p.font.bold = True
    p.font.color.rgb = BLUE_PRI

    pa_desc = tf_a.add_paragraph()
    pa_desc.text = "Step 1: Precursor filtering (±10 ppm) & dynamic chain enum -> Step 2: Molecular cleavage (C0 head, C1 chains, NL losses) -> Step 3: Continuous baseline scoring b_C"
    pa_desc.font.name = FONT_BODY
    pa_desc.font.size = Pt(8)
    pa_desc.font.color.rgb = TEXT_SUB

    # Panel b: Relational GNN
    pb_top = Inches(2.7)
    pb_h = Inches(2.35)
    box_b = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, r_left, pb_top, r_w, pb_h)
    box_b.fill.solid()
    box_b.fill.fore_color.rgb = BG_WHITE
    box_b.line.color.rgb = BORDER_LIGHT
    box_b.line.width = Pt(1)

    tf_b = box_b.text_frame
    tf_b.word_wrap = True
    tf_b.margin_left = tf_b.margin_right = tf_b.margin_top = Inches(0.08)
    p = tf_b.paragraphs[0]
    p.text = "b  Relational GNN: Candidate-local heterogeneous graph & residual reranker (Stage 2)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(9.5)
    p.font.bold = True
    p.font.color.rgb = INDIGO_PRI

    pb_desc = tf_b.add_paragraph()
    pb_desc.text = "Step 1: P/F/R/C Local Graph (0 leakage) -> Step 2: Transformer zS & FiLM modulation -> Step 3: Dual pooling (72% focus on chimeric base peaks) -> Step 4: Monotonic candidate fusion s_C = f(b_C) + λ·r_C (no Frankenstein CSA)"
    pb_desc.font.name = FONT_BODY
    pb_desc.font.size = Pt(8)
    pb_desc.font.color.rgb = TEXT_SUB

    # Panel c: Universal Arbitrator
    pc_top = Inches(5.15)
    pc_h = Inches(2.05)
    box_c = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, r_left, pc_top, r_w, pc_h)
    box_c.fill.solid()
    box_c.fill.fore_color.rgb = BG_WHITE
    box_c.line.color.rgb = BORDER_LIGHT
    box_c.line.width = Pt(1)

    tf_c = box_c.text_frame
    tf_c.word_wrap = True
    tf_c.margin_left = tf_c.margin_right = tf_c.margin_top = Inches(0.08)
    p = tf_c.paragraphs[0]
    p.text = "c  Universal physical evidence arbitration court: Conflict resolution & conservative delivery (Stage 3)"
    p.font.name = FONT_TITLE
    p.font.size = Pt(9.5)
    p.font.bold = True
    p.font.color.rgb = AMBER_PRI

    pc_desc = tf_c.add_paragraph()
    pc_desc.text = "Step 1: 10 Specialist courts & physical dossier -> Step 2: Constitutional laws (Tier 1 physical defense > neural score; PE vs PC 0.0000 Da court) -> Step 3: Zero sn-over-annotation decision tree (folds to PC 34:1) & MS2 mirror plot"
    pc_desc.font.name = FONT_BODY
    pc_desc.font.size = Pt(8)
    pc_desc.font.color.rgb = TEXT_SUB

    prs.save(str(output_path))
    print(f"Generated clean Nature Figure 1 PPTX at: {output_path}")

def main():
    svg_path = OUTPUT_DIR / "figure1_nature_style.svg"
    png_path = OUTPUT_DIR / "figure1_nature_style.png"
    pptx_path = OUTPUT_DIR / "figure1_nature_style.pptx"

    svg_content = build_clean_svg()
    with open(svg_path, "w", encoding="utf-8") as f:
        f.write(svg_content)
    print(f"Saved clean SVG at: {svg_path}")

    render_png(svg_path, png_path)
    build_clean_pptx(pptx_path)

if __name__ == "__main__":
    main()
