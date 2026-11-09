#!/usr/bin/env python3
"""
Generate Nature-publication-grade Figure 1 Flowchart for LipidExplorer + Relational GNN + Universal Arbitrator + LipidAgent.
Strictly conforms to the Nature visual reference layout:
- Left rail: High-level 4-stage pipeline with numbered circular badges and vertical arrows.
- Right side: 4 horizontally structured modular panels (a, b, c, d) with crisp flowchart elements.
- Clean scientific palette, no small text paragraphs, pure diagrams, mathematical formulas, and decision diamonds.
"""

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

def build_svg_flowchart() -> str:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1240 1460" width="1240" height="1460" style="background:#FFFFFF; font-family:-apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, 'Helvetica Neue', Arial, sans-serif;">
  <defs>
    <!-- Arrow Markers -->
    <marker id="arr-slate" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#475569"/>
    </marker>
    <marker id="arr-blue" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#1D4ED8"/>
    </marker>
    <marker id="arr-purple" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#7C3AED"/>
    </marker>
    <marker id="arr-green" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#047857"/>
    </marker>
    <marker id="arr-coral" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#DC2626"/>
    </marker>
    <marker id="arr-amber" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#D97706"/>
    </marker>
  </defs>

  <!-- Main Title -->
  <text x="28" y="26" font-size="13" font-weight="700" fill="#0F172A">Fig. 1 | End-to-end multi-stage deterministic rule engine, relational GNN reranker, and universal evidence arbitrator for lipidomics.</text>

  <!-- ========================================================================= -->
  <!-- LEFT RAIL: 4-STAGE GLOBAL PIPELINE                                        -->
  <!-- ========================================================================= -->
  <g transform="translate(28, 44)">
    <rect width="172" height="1396" rx="6" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
    
    <!-- Header -->
    <rect x="0" y="0" width="172" height="28" rx="6" fill="#0F172A"/>
    <rect x="0" y="20" width="172" height="8" fill="#0F172A"/>
    <text x="86" y="18" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle" letter-spacing="0.5">WORKFLOW PIPELINE</text>

    <!-- Stage 1 Card -->
    <g transform="translate(10, 42)">
      <rect width="152" height="66" rx="4" fill="#FFFFFF" stroke="#94A3B8" stroke-width="1"/>
      <circle cx="18" cy="18" r="8" fill="#0F172A"/>
      <text x="18" y="22" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">1</text>
      <text x="32" y="21" font-size="10" font-weight="700" fill="#0F172A">Raw LC-MS/MS</text>
      <text x="14" y="42" font-size="8" fill="#64748B">Precursor &amp; Centroids</text>
      <rect x="10" y="48" width="132" height="13" rx="2" fill="#F1F5F9"/>
      <text x="76" y="58" font-size="7" font-weight="600" fill="#475569" text-anchor="middle">mzML / ±10 ppm Index</text>
      <!-- Connector line to panel a -->
      <line x1="152" y1="33" x2="194" y2="33" stroke="#94A3B8" stroke-width="1.2" stroke-dasharray="3,3"/>
    </g>

    <!-- Arrow 1 -> 2 -->
    <line x1="86" y1="114" x2="86" y2="170" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>

    <!-- Stage 2 Card -->
    <g transform="translate(10, 176)">
      <rect width="152" height="74" rx="4" fill="#FFFFFF" stroke="#1D4ED8" stroke-width="1"/>
      <circle cx="18" cy="18" r="8" fill="#1D4ED8"/>
      <text x="18" y="22" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">2</text>
      <text x="32" y="21" font-size="10" font-weight="700" fill="#1D4ED8">Rule Engine</text>
      <text x="14" y="42" font-size="8" fill="#475569">LipidExplorer (Numba)</text>
      <rect x="10" y="52" width="132" height="15" rx="2" fill="#EFF6FF"/>
      <text x="76" y="63" font-size="7.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">Baseline score b_C</text>
      <!-- Connector line to panel b -->
      <line x1="152" y1="37" x2="194" y2="100" stroke="#1D4ED8" stroke-width="1.2" stroke-dasharray="3,3"/>
    </g>

    <!-- Arrow 2 -> 3 -->
    <line x1="86" y1="256" x2="86" y2="310" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>

    <!-- Stage 3 Card -->
    <g transform="translate(10, 316)">
      <rect width="152" height="74" rx="4" fill="#FFFFFF" stroke="#7C3AED" stroke-width="1"/>
      <circle cx="18" cy="18" r="8" fill="#7C3AED"/>
      <text x="18" y="22" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">3</text>
      <text x="32" y="21" font-size="10" font-weight="700" fill="#7C3AED">Relational GNN</text>
      <text x="14" y="42" font-size="8" fill="#475569">Candidate-Local Graph</text>
      <rect x="10" y="52" width="132" height="15" rx="2" fill="#F5F3FF"/>
      <text x="76" y="63" font-size="7.5" font-weight="700" fill="#7C3AED" text-anchor="middle">Fused score s_C</text>
      <!-- Connector line to panel c -->
      <line x1="152" y1="37" x2="194" y2="300" stroke="#7C3AED" stroke-width="1.2" stroke-dasharray="3,3"/>
    </g>

    <!-- Arrow 3 -> 4 -->
    <line x1="86" y1="396" x2="86" y2="450" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>

    <!-- Stage 4 Card -->
    <g transform="translate(10, 456)">
      <rect width="152" height="74" rx="4" fill="#FFFFFF" stroke="#047857" stroke-width="1"/>
      <circle cx="18" cy="18" r="8" fill="#047857"/>
      <text x="18" y="22" font-size="9" font-weight="700" fill="#FFFFFF" text-anchor="middle">4</text>
      <text x="32" y="21" font-size="10" font-weight="700" fill="#047857">Physical Court</text>
      <text x="14" y="42" font-size="8" fill="#475569">Arbitrator &amp; Agent</text>
      <rect x="10" y="52" width="132" height="15" rx="2" fill="#ECFDF5"/>
      <text x="76" y="63" font-size="7.5" font-weight="700" fill="#047857" text-anchor="middle">Grade A-D Output</text>
      <!-- Connector line to panel d -->
      <line x1="152" y1="37" x2="194" y2="520" stroke="#047857" stroke-width="1.2" stroke-dasharray="3,3"/>
    </g>

    <!-- Left Rail Mini Summary Footer -->
    <g transform="translate(10, 1310)">
      <rect width="152" height="70" rx="3" fill="#FFFFFF" stroke="#E2E8F0"/>
      <text x="76" y="16" font-size="7.5" font-weight="700" fill="#0F172A" text-anchor="middle">Core Guarantees</text>
      <text x="12" y="32" font-size="7" fill="#64748B">• 0-Leakage Graph Isolation</text>
      <text x="12" y="45" font-size="7" fill="#64748B">• Tier 1 Protection Law</text>
      <text x="12" y="58" font-size="7" fill="#64748B">• Closed Mass Balance</text>
    </g>
  </g>

  <!-- ========================================================================= -->
  <!-- RIGHT SIDE: 4 MODULAR PANELS (a, b, c, d)                                 -->
  <!-- ========================================================================= -->

  <!-- ========================================================================= -->
  <!-- PANEL a: Data Acquisition & Precursor Indexing                            -->
  <!-- ========================================================================= -->
  <g transform="translate(224, 44)">
    <rect width="988" height="202" rx="6" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1"/>
    
    <!-- Title -->
    <text x="16" y="22" font-size="12" font-weight="800" fill="#0F172A">a</text>
    <text x="32" y="22" font-size="10.5" font-weight="700" fill="#0F172A">LC-MS/MS data acquisition, spectrum centroiding &amp; precursor mass indexing</text>

    <!-- Flowchart Step 1: Raw LC-MS/MS Chromatogram -->
    <g transform="translate(16, 36)">
      <rect width="280" height="150" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">1. Raw LC-MS/MS Chromatogram</text>
      
      <!-- Mini Chromatogram Graphic -->
      <g transform="translate(16, 30)">
        <rect width="248" height="96" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        <line x1="20" y1="80" x2="235" y2="80" stroke="#94A3B8" stroke-width="1"/>
        <line x1="20" y1="80" x2="20" y2="15" stroke="#94A3B8" stroke-width="1"/>
        <text x="235" y="90" font-size="6.5" fill="#64748B" text-anchor="end">RT (min)</text>
        <text x="15" y="18" font-size="6.5" fill="#64748B">TIC / XIC</text>

        <!-- Peak Curves -->
        <path d="M 25 80 Q 50 80 65 65 Q 80 50 90 75 Q 100 80 115 80 Q 130 80 145 22 Q 155 22 165 80 Q 185 80 205 70 Q 215 80 230 80" fill="none" stroke="#94A3B8" stroke-width="1.2"/>
        <path d="M 125 80 Q 140 80 150 25 Q 155 25 165 80" fill="none" stroke="#1D4ED8" stroke-width="2"/>
        
        <!-- Precursor Tag -->
        <circle cx="152" cy="25" r="3" fill="#DC2626"/>
        <line x1="152" y1="25" x2="152" y2="80" stroke="#DC2626" stroke-width="1" stroke-dasharray="2,2"/>
        <rect x="100" y="8" width="105" height="14" rx="2" fill="#FEF2F2" stroke="#FCA5A5"/>
        <text x="152" y="18" font-size="6.8" font-weight="700" fill="#DC2626" text-anchor="middle">Precursor m/z 760.5851</text>
      </g>
      <text x="140" y="140" font-size="7" fill="#64748B" text-anchor="middle">DDA/DIA Scan: Retention Time t_R = 7.42 min</text>
    </g>

    <!-- Flow Arrow 1 -> 2 -->
    <line x1="302" y1="110" x2="340" y2="110" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>
    <text x="321" y="104" font-size="7" font-weight="700" fill="#64748B" text-anchor="middle">Extract</text>

    <!-- Flowchart Step 2: MS2 Centroid Peak Spectrum -->
    <g transform="translate(346, 36)">
      <rect width="280" height="150" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">2. MS2 Centroid Spectrum</text>
      
      <!-- Mini Needle Spectrum Graphic -->
      <g transform="translate(16, 30)">
        <rect width="248" height="96" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        <line x1="20" y1="80" x2="235" y2="80" stroke="#94A3B8" stroke-width="1"/>
        <line x1="20" y1="80" x2="20" y2="15" stroke="#94A3B8" stroke-width="1"/>
        <text x="235" y="90" font-size="6.5" fill="#64748B" text-anchor="end">m/z</text>
        <text x="15" y="18" font-size="6.5" fill="#64748B">Rel. Int. (%)</text>

        <!-- Peak Needles -->
        <!-- Diagnostic Headgroup Peak -->
        <line x1="50" y1="80" x2="50" y2="25" stroke="#1D4ED8" stroke-width="1.8"/>
        <circle cx="50" cy="25" r="2.5" fill="#1D4ED8"/>
        <text x="50" y="20" font-size="6.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">184.07</text>

        <!-- Acyl Peaks -->
        <line x1="110" y1="80" x2="110" y2="45" stroke="#047857" stroke-width="1.5"/>
        <circle cx="110" cy="45" r="2" fill="#047857"/>
        <text x="110" y="40" font-size="6" fill="#047857" text-anchor="middle">255.23</text>

        <line x1="125" y1="80" x2="125" y2="40" stroke="#047857" stroke-width="1.5"/>
        <circle cx="125" cy="40" r="2" fill="#047857"/>
        <text x="125" y="35" font-size="6" fill="#047857" text-anchor="middle">281.25</text>

        <!-- Lyso / NL Peaks -->
        <line x1="160" y1="80" x2="160" y2="52" stroke="#7C3AED" stroke-width="1.5"/>
        <line x1="180" y1="80" x2="180" y2="60" stroke="#94A3B8" stroke-width="1"/>
        <!-- Precursor remnant -->
        <line x1="220" y1="80" x2="220" y2="35" stroke="#DC2626" stroke-width="1.5"/>
        <text x="220" y="30" font-size="6" fill="#DC2626" text-anchor="middle">760.58</text>
      </g>
      <text x="140" y="140" font-size="7" fill="#64748B" text-anchor="middle">Centroid Peaks: S = {(m_i, I_i)} (N_peaks = 128)</text>
    </g>

    <!-- Flow Arrow 2 -> 3 -->
    <line x1="632" y1="110" x2="670" y2="110" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>
    <text x="651" y="104" font-size="7" font-weight="700" fill="#64748B" text-anchor="middle">Search</text>

    <!-- Flowchart Step 3: Numba JIT Precursor Filter -->
    <g transform="translate(676, 36)">
      <rect width="296" height="150" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">3. Fast Precursor Filtering (Numba JIT)</text>
      
      <!-- Binary Index Graphic -->
      <g transform="translate(16, 30)">
        <rect width="264" height="96" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        
        <!-- Mass Window Box -->
        <rect x="20" y="15" width="224" height="30" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
        <text x="132" y="28" font-size="7.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">Precursor Query: 760.5851 ± 10 ppm</text>
        <text x="132" y="40" font-size="6.8" fill="#475569" text-anchor="middle">Search Window: [760.5775 — 760.5927] Da</text>

        <!-- Matched Adduct Classes -->
        <g transform="translate(20, 52)">
          <rect x="0" y="0" width="70" height="24" rx="2" fill="#F1F5F9" stroke="#CBD5E1"/>
          <text x="35" y="11" font-size="6.5" font-weight="700" fill="#0F172A" text-anchor="middle">PC [M+H]+</text>
          <text x="35" y="21" font-size="5.8" fill="#047857" text-anchor="middle">Δm = +1.1 ppm</text>

          <rect x="76" y="0" width="72" height="24" rx="2" fill="#F1F5F9" stroke="#CBD5E1"/>
          <text x="112" y="11" font-size="6.5" font-weight="700" fill="#0F172A" text-anchor="middle">PE [M+H+CH2]+</text>
          <text x="112" y="21" font-size="5.8" fill="#D97706" text-anchor="middle">Δm = -3.4 ppm</text>

          <rect x="154" y="0" width="70" height="24" rx="2" fill="#F1F5F9" stroke="#CBD5E1"/>
          <text x="189" y="11" font-size="6.5" font-weight="700" fill="#0F172A" text-anchor="middle">TG [M+NH4]+</text>
          <text x="189" y="21" font-size="5.8" fill="#DC2626" text-anchor="middle">Out of Range</text>
        </g>
      </g>
      <text x="148" y="140" font-size="7" font-weight="600" fill="#047857" text-anchor="middle">Binary Index Lookup: O(log N) in &lt; 0.2 ms</text>
    </g>
  </g>

  <!-- ========================================================================= -->
  <!-- PANEL b: Deterministic Rule Engine (LipidExplorer)                        -->
  <!-- ========================================================================= -->
  <g transform="translate(224, 258)">
    <rect width="988" height="294" rx="6" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1"/>
    
    <!-- Title -->
    <text x="16" y="22" font-size="12" font-weight="800" fill="#0F172A">b</text>
    <text x="32" y="22" font-size="10.5" font-weight="700" fill="#0F172A">LipidExplorer: combinatorial chain enumeration, cleavage rules &amp; baseline scoring</text>

    <!-- Sub-Block 1: Dynamic Chain Combinatorics -->
    <g transform="translate(16, 36)">
      <rect width="280" height="242" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">1. Dynamic Chain Combinatorics</text>
      
      <!-- Grid Graphic -->
      <g transform="translate(16, 30)">
        <rect width="248" height="182" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="124" y="18" font-size="7.5" font-weight="700" fill="#0F172A" text-anchor="middle">Acyl Chains: 8 ≤ C ≤ 30, 0 ≤ DB ≤ 8</text>
        
        <!-- Table Header -->
        <rect x="14" y="28" width="220" height="16" fill="#F1F5F9"/>
        <text x="45" y="39" font-size="6.5" font-weight="700" fill="#475569" text-anchor="middle">sn-1 Chain</text>
        <text x="105" y="39" font-size="6.5" font-weight="700" fill="#475569" text-anchor="middle">sn-2 Chain</text>
        <text x="165" y="39" font-size="6.5" font-weight="700" fill="#475569" text-anchor="middle">Sum Formula</text>
        <text x="210" y="39" font-size="6.5" font-weight="700" fill="#475569" text-anchor="middle">Δm</text>

        <!-- Rows -->
        <g transform="translate(14, 46)">
          <rect x="0" y="0" width="220" height="18" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="31" y="12" font-size="6.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">FA 16:0</text>
          <text x="91" y="12" font-size="6.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">FA 18:1</text>
          <text x="151" y="12" font-size="6.5" fill="#334155" text-anchor="middle">C42 H82 N O8 P</text>
          <text x="196" y="12" font-size="6.5" font-weight="700" fill="#047857" text-anchor="middle">0.8 ppm</text>

          <rect x="0" y="20" width="220" height="18" fill="#FFFFFF" stroke="#E2E8F0"/>
          <text x="31" y="32" font-size="6.5" fill="#334155" text-anchor="middle">FA 18:0</text>
          <text x="91" y="32" font-size="6.5" fill="#334155" text-anchor="middle">FA 16:1</text>
          <text x="151" y="32" font-size="6.5" fill="#334155" text-anchor="middle">C42 H82 N O8 P</text>
          <text x="196" y="32" font-size="6.5" font-weight="700" fill="#047857" text-anchor="middle">0.8 ppm</text>

          <rect x="0" y="40" width="220" height="18" fill="#FFFFFF" stroke="#E2E8F0"/>
          <text x="31" y="52" font-size="6.5" fill="#334155" text-anchor="middle">FA 14:0</text>
          <text x="91" y="52" font-size="6.5" fill="#334155" text-anchor="middle">FA 20:1</text>
          <text x="151" y="52" font-size="6.5" fill="#334155" text-anchor="middle">C42 H82 N O8 P</text>
          <text x="196" y="52" font-size="6.5" font-weight="700" fill="#047857" text-anchor="middle">0.8 ppm</text>

          <rect x="0" y="60" width="220" height="18" fill="#FFFFFF" stroke="#E2E8F0"/>
          <text x="31" y="72" font-size="6.5" fill="#334155" text-anchor="middle">FA 17:0</text>
          <text x="91" y="72" font-size="6.5" fill="#334155" text-anchor="middle">FA 17:1</text>
          <text x="151" y="72" font-size="6.5" fill="#334155" text-anchor="middle">C42 H82 N O8 P</text>
          <text x="196" y="72" font-size="6.5" fill="#D97706" text-anchor="middle">Odd chain</text>

          <rect x="0" y="80" width="220" height="18" fill="#FFFFFF" stroke="#E2E8F0"/>
          <text x="31" y="92" font-size="6.5" fill="#64748B" text-anchor="middle">FA 15:0</text>
          <text x="91" y="92" font-size="6.5" fill="#64748B" text-anchor="middle">FA 19:1</text>
          <text x="151" y="92" font-size="6.5" fill="#64748B" text-anchor="middle">C42 H82 N O8 P</text>
          <text x="196" y="92" font-size="6.5" fill="#64748B" text-anchor="middle">Rare</text>
        </g>
        
        <text x="124" y="168" font-size="6.8" font-weight="600" fill="#475569" text-anchor="middle">Dynamic Combinatorial Enumeration (chain_enum.py)</text>
      </g>
      <text x="140" y="228" font-size="7" fill="#64748B" text-anchor="middle">Closed sum composition C34:1 matches precursor</text>
    </g>

    <!-- Flow Arrow b1 -> b2 -->
    <line x1="302" y1="150" x2="340" y2="150" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>
    <text x="321" y="144" font-size="7" font-weight="700" fill="#64748B" text-anchor="middle">Rules</text>

    <!-- Sub-Block 2: 517 XML In-Silico Cleavage Rules -->
    <g transform="translate(346, 36)">
      <rect width="320" height="242" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">2. 517 XML In-Silico Cleavage Rules</text>
      
      <!-- Lipid Backbone Cleavage Diagram -->
      <g transform="translate(16, 30)">
        <rect width="288" height="182" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        
        <!-- Chemical Schematic -->
        <g transform="translate(20, 20)">
          <!-- Glycerol Backbone -->
          <rect x="70" y="15" width="22" height="95" rx="3" fill="#F1F5F9" stroke="#94A3B8"/>
          <text x="81" y="32" font-size="6.5" font-weight="700" fill="#475569" text-anchor="middle">sn-1</text>
          <text x="81" y="65" font-size="6.5" font-weight="700" fill="#475569" text-anchor="middle">sn-2</text>
          <text x="81" y="98" font-size="6.5" font-weight="700" fill="#475569" text-anchor="middle">sn-3</text>

          <!-- Headgroup (sn-3) -->
          <line x1="92" y1="95" x2="135" y2="95" stroke="#1D4ED8" stroke-width="2"/>
          <rect x="135" y="82" width="100" height="26" rx="3" fill="#EFF6FF" stroke="#1D4ED8"/>
          <text x="185" y="95" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">Phosphocholine (HG)</text>
          <text x="185" y="104" font-size="6" fill="#1D4ED8" text-anchor="middle">m/z 184.074 / 168.043</text>

          <!-- Scissile line 1 -->
          <line x1="115" y1="75" x2="115" y2="115" stroke="#DC2626" stroke-width="1.2" stroke-dasharray="2,2"/>
          <text x="115" y="72" font-size="6" font-weight="700" fill="#DC2626" text-anchor="middle">Cut 1</text>

          <!-- Acyl Chain 1 (sn-1) -->
          <line x1="70" y1="30" x2="25" y2="30" stroke="#047857" stroke-width="2"/>
          <rect x="-15" y="18" width="40" height="24" rx="2" fill="#ECFDF5" stroke="#047857"/>
          <text x="5" y="30" font-size="6.5" font-weight="700" fill="#047857" text-anchor="middle">FA 16:0</text>
          <text x="5" y="38" font-size="5.5" fill="#047857" text-anchor="middle">255.23 Da</text>

          <!-- Scissile line 2 -->
          <line x1="45" y1="12" x2="45" y2="48" stroke="#DC2626" stroke-width="1.2" stroke-dasharray="2,2"/>
          <text x="45" y="10" font-size="6" font-weight="700" fill="#DC2626" text-anchor="middle">Cut 2</text>

          <!-- Acyl Chain 2 (sn-2) -->
          <line x1="70" y1="63" x2="25" y2="63" stroke="#047857" stroke-width="2"/>
          <rect x="-15" y="51" width="40" height="24" rx="2" fill="#ECFDF5" stroke="#047857"/>
          <text x="5" y="63" font-size="6.5" font-weight="700" fill="#047857" text-anchor="middle">FA 18:1</text>
          <text x="5" y="71" font-size="5.5" fill="#047857" text-anchor="middle">281.25 Da</text>

          <!-- Scissile line 3 -->
          <line x1="45" y1="52" x2="45" y2="78" stroke="#DC2626" stroke-width="1.2" stroke-dasharray="2,2"/>
          <text x="45" y="50" font-size="6" font-weight="700" fill="#DC2626" text-anchor="middle">Cut 3</text>
        </g>

        <!-- Rule Description Bar -->
        <rect x="14" y="145" width="260" height="26" rx="2" fill="#F8FAFC" stroke="#E2E8F0"/>
        <text x="144" y="156" font-size="6.5" font-weight="700" fill="#0F172A" text-anchor="middle">libraryadd.xml: 517 Rules, 20 Adducts, 10,089 Cleavage Transitions</text>
        <text x="144" y="166" font-size="6" fill="#64748B" text-anchor="middle">Generates theoretical m/z for Headgroup, Carboxylates &amp; Neutral Losses</text>
      </g>
      <text x="160" y="228" font-size="7" fill="#64748B" text-anchor="middle">Deterministic cleavage tree evaluated via ms2_match.py</text>
    </g>

    <!-- Flow Arrow b2 -> b3 -->
    <line x1="672" y1="150" x2="710" y2="150" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>
    <text x="691" y="144" font-size="7" font-weight="700" fill="#64748B" text-anchor="middle">Score</text>

    <!-- Sub-Block 3: Continuous Scoring & CSA Candidate Pool -->
    <g transform="translate(716, 36)">
      <rect width="256" height="242" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">3. Scoring &amp; CSA Candidate Pool</text>
      
      <!-- Scoring Formula & Candidate Pool Graphic -->
      <g transform="translate(16, 30)">
        <rect width="224" height="182" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        
        <!-- Formula Card -->
        <rect x="10" y="10" width="204" height="34" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
        <text x="112" y="24" font-size="7.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">b_C = w_class S_class + w_chain S_chain + w_NL S_NL</text>
        <text x="112" y="36" font-size="6.5" fill="#475569" text-anchor="middle">Weighted MS2 Peak Matching &amp; Intensity Overlap</text>

        <!-- Candidate Pool Cards -->
        <g transform="translate(10, 52)">
          <text x="0" y="10" font-size="7" font-weight="700" fill="#0F172A">Ordinary Candidate Pool {C_k}:</text>

          <!-- Candidate 1 -->
          <rect x="0" y="16" width="204" height="26" rx="2" fill="#F0FDF4" stroke="#86EFAC"/>
          <text x="10" y="29" font-size="7" font-weight="700" fill="#047857">C1: PC 16:0_18:1</text>
          <text x="10" y="38" font-size="6" fill="#15803D">Headgroup + FA 16:0 + FA 18:1</text>
          <rect x="154" y="20" width="44" height="18" rx="2" fill="#DCFCE7"/>
          <text x="176" y="32" font-size="7" font-weight="700" fill="#047857" text-anchor="middle">b_C = 0.84</text>

          <!-- Candidate 2 -->
          <rect x="0" y="46" width="204" height="26" rx="2" fill="#FFFFFF" stroke="#E2E8F0"/>
          <text x="10" y="59" font-size="7" font-weight="600" fill="#334155">C2: PC 18:0_16:1</text>
          <text x="10" y="68" font-size="6" fill="#64748B">Headgroup + FA 18:0 (weak)</text>
          <rect x="154" y="50" width="44" height="18" rx="2" fill="#F1F5F9"/>
          <text x="176" y="62" font-size="7" font-weight="600" fill="#475569" text-anchor="middle">b_C = 0.62</text>

          <!-- Candidate 3 -->
          <rect x="0" y="76" width="204" height="26" rx="2" fill="#FFFFFF" stroke="#E2E8F0"/>
          <text x="10" y="89" font-size="7" font-weight="600" fill="#64748B">C3: PE 18:0_19:1</text>
          <text x="10" y="98" font-size="6" fill="#94A3B8">Isobaric match, no PE HG</text>
          <rect x="154" y="80" width="44" height="18" rx="2" fill="#F1F5F9"/>
          <text x="176" y="92" font-size="7" font-weight="600" fill="#64748B" text-anchor="middle">b_C = 0.35</text>
        </g>
      </g>
      <text x="128" y="228" font-size="7" font-weight="600" fill="#1D4ED8" text-anchor="middle">Top-K candidates passed to GNN Reranker</text>
    </g>
  </g>

  <!-- ========================================================================= -->
  <!-- PANEL c: Relational GNN Reranker (graph/rerank)                           -->
  <!-- ========================================================================= -->
  <g transform="translate(224, 562)">
    <rect width="988" height="348" rx="6" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1"/>
    
    <!-- Title -->
    <text x="16" y="22" font-size="12" font-weight="800" fill="#0F172A">c</text>
    <text x="32" y="22" font-size="10.5" font-weight="700" fill="#0F172A">Relational GNN: candidate-local graph, FiLM modulation &amp; dual-branch fusion</text>

    <!-- Sub-Block 1: Candidate-Local Graph Construction -->
    <g transform="translate(16, 36)">
      <rect width="280" height="298" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">1. Candidate-Local Graph (0-Leakage)</text>
      
      <!-- Graph Topology Graphic -->
      <g transform="translate(16, 30)">
        <rect width="248" height="236" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        
        <!-- Legend of 4 Node Types -->
        <g transform="translate(14, 12)">
          <circle cx="6" cy="6" r="5" fill="#0F172A"/>
          <text x="15" y="9" font-size="6.5" font-weight="700" fill="#0F172A">P (Precursor)</text>

          <circle cx="78" cy="6" r="5" fill="#1D4ED8"/>
          <text x="87" y="9" font-size="6.5" font-weight="700" fill="#1D4ED8">F (Fragment)</text>

          <circle cx="145" cy="6" r="5" fill="#7C3AED"/>
          <text x="154" y="9" font-size="6.5" font-weight="700" fill="#7C3AED">R (Rule)</text>

          <circle cx="198" cy="6" r="5" fill="#DC2626"/>
          <text x="207" y="9" font-size="6.5" font-weight="700" fill="#DC2626">C (Cand)</text>
        </g>

        <!-- Actual Graph Nodes & Edges -->
        <g transform="translate(20, 36)">
          <!-- Node P -->
          <circle cx="104" cy="20" r="12" fill="#F1F5F9" stroke="#0F172A" stroke-width="2"/>
          <text x="104" y="24" font-size="9" font-weight="800" fill="#0F172A" text-anchor="middle">P</text>

          <!-- Edge P -> C -->
          <line x1="104" y1="32" x2="104" y2="70" stroke="#DC2626" stroke-width="1.5" marker-end="url(#arr-coral)"/>
          <text x="114" y="54" font-size="6" fill="#DC2626">P-C</text>

          <!-- Node C -->
          <circle cx="104" cy="82" r="12" fill="#FEF2F2" stroke="#DC2626" stroke-width="2"/>
          <text x="104" y="86" font-size="9" font-weight="800" fill="#DC2626" text-anchor="middle">C</text>

          <!-- Edge C -> R1, R2 -->
          <line x1="94" y1="90" x2="45" y2="125" stroke="#7C3AED" stroke-width="1.2" marker-end="url(#arr-purple)"/>
          <line x1="114" y1="90" x2="165" y2="125" stroke="#7C3AED" stroke-width="1.2" marker-end="url(#arr-purple)"/>

          <!-- Nodes R1, R2 -->
          <circle cx="40" cy="132" r="10" fill="#F5F3FF" stroke="#7C3AED" stroke-width="1.5"/>
          <text x="40" y="135" font-size="7.5" font-weight="700" fill="#7C3AED" text-anchor="middle">R1</text>
          <text x="40" y="148" font-size="5.5" fill="#64748B" text-anchor="middle">HG rule</text>

          <circle cx="170" cy="132" r="10" fill="#F5F3FF" stroke="#7C3AED" stroke-width="1.5"/>
          <text x="170" y="135" font-size="7.5" font-weight="700" fill="#7C3AED" text-anchor="middle">R2</text>
          <text x="170" y="148" font-size="5.5" fill="#64748B" text-anchor="middle">FA rule</text>

          <!-- Edge R -> F -->
          <line x1="40" y1="142" x2="40" y2="175" stroke="#1D4ED8" stroke-width="1.2" marker-end="url(#arr-blue)"/>
          <line x1="165" y1="142" x2="140" y2="175" stroke="#1D4ED8" stroke-width="1.2" marker-end="url(#arr-blue)"/>
          <line x1="175" y1="142" x2="195" y2="175" stroke="#1D4ED8" stroke-width="1.2" marker-end="url(#arr-blue)"/>

          <!-- Nodes F (Matched Fragment Peaks) -->
          <circle cx="40" cy="184" r="9" fill="#EFF6FF" stroke="#1D4ED8" stroke-width="1.5"/>
          <text x="40" y="187" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">F1</text>

          <circle cx="135" cy="184" r="9" fill="#EFF6FF" stroke="#1D4ED8" stroke-width="1.5"/>
          <text x="135" y="187" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">F2</text>

          <circle cx="200" cy="184" r="9" fill="#EFF6FF" stroke="#1D4ED8" stroke-width="1.5"/>
          <text x="200" y="187" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">F3</text>
        </g>

        <!-- Isolation Note -->
        <rect x="14" y="210" width="220" height="18" rx="2" fill="#F8FAFC" stroke="#E2E8F0"/>
        <text x="124" y="222" font-size="6.5" font-weight="700" fill="#0F172A" text-anchor="middle">Zero Leakage: Isolated Subgraph per Candidate C_k</text>
      </g>
      <text x="140" y="284" font-size="7" fill="#64748B" text-anchor="middle">6 edge types: REL_MATCH, REL_RULE_PARENT, C-F, C-R</text>
    </g>

    <!-- Flow Arrow c1 -> c2 -->
    <line x1="302" y1="175" x2="340" y2="175" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>
    <text x="321" y="169" font-size="7" font-weight="700" fill="#64748B" text-anchor="middle">GNN</text>

    <!-- Sub-Block 2: Spectrum Transformer & FiLM Relational GNN -->
    <g transform="translate(346, 36)">
      <rect width="320" height="298" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">2. Spectrum Transformer &amp; FiLM-Modulated GNN</text>
      
      <!-- GNN Architecture Graphic -->
      <g transform="translate(16, 30)">
        <rect width="288" height="236" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        
        <!-- NativeSpectrumEncoder Box -->
        <g transform="translate(14, 12)">
          <rect width="260" height="48" rx="3" fill="#F1F5F9" stroke="#94A3B8"/>
          <text x="10" y="15" font-size="7" font-weight="700" fill="#0F172A">NativeSpectrumEncoder (Transformer)</text>
          
          <rect x="10" y="22" width="115" height="20" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
          <text x="67" y="35" font-size="6.5" font-weight="600" fill="#1D4ED8" text-anchor="middle">Global z_S ∈ ℝ¹²⁸</text>

          <rect x="135" y="22" width="115" height="20" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
          <text x="192" y="35" font-size="6.5" font-weight="600" fill="#475569" text-anchor="middle">Peaks H^peak ∈ ℝ^(Np×128)</text>
        </g>

        <!-- Down Arrow to FiLM Modulation -->
        <line x1="144" y1="62" x2="144" y2="82" stroke="#64748B" stroke-width="1.2" marker-end="url(#arr-slate)"/>

        <!-- FiLM Modulation Box -->
        <g transform="translate(14, 84)">
          <rect width="260" height="64" rx="3" fill="#F5F3FF" stroke="#C4B5FD"/>
          <text x="130" y="16" font-size="7.5" font-weight="700" fill="#7C3AED" text-anchor="middle">FiLM Spectrum Feature Modulation Layer</text>
          
          <!-- Formula -->
          <rect x="15" y="24" width="230" height="20" rx="2" fill="#FFFFFF" stroke="#DDD6FE"/>
          <text x="130" y="37" font-size="7" font-weight="700" fill="#6D28D9" text-anchor="middle">h̃ = (1 + 0.1 · tanh(γ(z_S))) ⊙ LN(h) + β(z_S)</text>
          
          <text x="130" y="56" font-size="6" fill="#6D28D9" text-anchor="middle">Conditions graph fragment nodes on global spectrum background</text>
        </g>

        <!-- Down Arrow to Relational Attention -->
        <line x1="144" y1="150" x2="144" y2="168" stroke="#64748B" stroke-width="1.2" marker-end="url(#arr-slate)"/>

        <!-- Relational Graph Attention -->
        <g transform="translate(14, 170)">
          <rect width="260" height="52" rx="3" fill="#EFF6FF" stroke="#93C5FD"/>
          <text x="130" y="15" font-size="7.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">4-Head Relational Graph Attention</text>
          
          <!-- Edge-type attention channels -->
          <g transform="translate(10, 22)">
            <rect x="0" y="0" width="55" height="22" rx="2" fill="#FFFFFF" stroke="#BFDBFE"/>
            <text x="27" y="14" font-size="6" font-weight="700" fill="#1D4ED8" text-anchor="middle">Head 1 (P-C)</text>

            <rect x="62" y="0" width="55" height="22" rx="2" fill="#FFFFFF" stroke="#BFDBFE"/>
            <text x="89" y="14" font-size="6" font-weight="700" fill="#1D4ED8" text-anchor="middle">Head 2 (C-R)</text>

            <rect x="124" y="0" width="55" height="22" rx="2" fill="#FFFFFF" stroke="#BFDBFE"/>
            <text x="151" y="14" font-size="6" font-weight="700" fill="#1D4ED8" text-anchor="middle">Head 3 (R-F)</text>

            <rect x="186" y="0" width="54" height="22" rx="2" fill="#FFFFFF" stroke="#BFDBFE"/>
            <text x="213" y="14" font-size="6" font-weight="700" fill="#1D4ED8" text-anchor="middle">Head 4 (F-P)</text>
          </g>
        </g>
      </g>
      <text x="160" y="284" font-size="7" fill="#64748B" text-anchor="middle">Updates candidate node representation h_C with chemistry context</text>
    </g>

    <!-- Flow Arrow c2 -> c3 -->
    <line x1="672" y1="175" x2="710" y2="175" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>
    <text x="691" y="169" font-size="7" font-weight="700" fill="#64748B" text-anchor="middle">Fuse</text>

    <!-- Sub-Block 3: Dual-Branch Pooling & Residual Fusion -->
    <g transform="translate(716, 36)">
      <rect width="256" height="298" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">3. Dual Pooling &amp; Residual Fusion</text>
      
      <!-- Dual Branch Graphic -->
      <g transform="translate(16, 30)">
        <rect width="224" height="236" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        
        <!-- Branch 1: Explained Fragment Pool -->
        <g transform="translate(10, 10)">
          <rect width="204" height="42" rx="2" fill="#ECFDF5" stroke="#A7F3D0"/>
          <text x="10" y="14" font-size="6.8" font-weight="700" fill="#047857">Branch 1: Fragment Attention Pool</text>
          <text x="102" y="30" font-size="6.5" font-weight="600" fill="#065F46" text-anchor="middle">h_C^F = Σ_i α_i h_{f_i}^F (Explained Energy)</text>
        </g>

        <!-- Branch 2: Unexplained Spectrum Pool (Chimeric Penalty) -->
        <g transform="translate(10, 58)">
          <rect width="204" height="48" rx="2" fill="#FEF2F2" stroke="#FECACA"/>
          <text x="10" y="14" font-size="6.8" font-weight="700" fill="#DC2626">Branch 2: Unexplained Spectrum Pool</text>
          <text x="102" y="28" font-size="6.2" font-weight="600" fill="#991B1B" text-anchor="middle">z_C^unexp (72% attn on chimeric base peaks)</text>
          <text x="102" y="40" font-size="5.8" fill="#B91C1C" text-anchor="middle">Penalizes chimeric co-eluting peaks</text>
        </g>

        <!-- Convergence to Fusion -->
        <line x1="112" y1="108" x2="112" y2="124" stroke="#64748B" stroke-width="1.2" marker-end="url(#arr-slate)"/>

        <!-- Residual Fusion Card -->
        <g transform="translate(10, 126)">
          <rect width="204" height="46" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="102" y="15" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">Candidate Residual Fusion</text>
          <text x="102" y="28" font-size="6.8" font-weight="700" fill="#1E40AF" text-anchor="middle">s_C = f(b_C) + λ · tanh(q_C - q̄)</text>
          <text x="102" y="39" font-size="5.8" fill="#475569" text-anchor="middle">Strict monotonicity over baseline b_C</text>
        </g>

        <!-- Final Pooling LogSumExp -->
        <g transform="translate(10, 178)">
          <rect width="204" height="48" rx="2" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="102" y="15" font-size="6.8" font-weight="700" fill="#0F172A" text-anchor="middle">Annealed LogSumExp &amp; Winner Selection</text>
          <text x="102" y="28" font-size="6.2" font-weight="600" fill="#475569" text-anchor="middle">S_H = τ · log Σ exp(s_C / τ) → Cand C*</text>
          
          <rect x="52" y="32" width="100" height="12" rx="2" fill="#DCFCE7"/>
          <text x="102" y="41" font-size="6" font-weight="700" fill="#047857" text-anchor="middle">Winner: PC 16:0_18:1 (Rank 1)</text>
        </g>
      </g>
      <text x="128" y="284" font-size="7" font-weight="600" fill="#7C3AED" text-anchor="middle">Re-ranked candidates sent to Physical Arbitrator</text>
    </g>
  </g>

  <!-- ========================================================================= -->
  <!-- PANEL d: Universal Evidence Arbitrator & LipidAgent                       -->
  <!-- ========================================================================= -->
  <g transform="translate(224, 924)">
    <rect width="988" height="516" rx="6" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1"/>
    
    <!-- Title -->
    <text x="16" y="22" font-size="12" font-weight="800" fill="#0F172A">d</text>
    <text x="32" y="22" font-size="10.5" font-weight="700" fill="#0F172A">Universal Evidence Arbitrator: constitutional courts, shorthand folding &amp; LipidAgent</text>

    <!-- Sub-Block 1: 10 Specialist Evidence Clusters -->
    <g transform="translate(16, 36)">
      <rect width="250" height="466" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">1. 10 Specialist Tool Clusters</text>
      
      <!-- Cluster Matrix Graphic -->
      <g transform="translate(14, 30)">
        <rect width="222" height="402" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="111" y="16" font-size="7.5" font-weight="700" fill="#0F172A" text-anchor="middle">Universal Tool Clusters (universal_arbitrator.py)</text>

        <!-- 10 Cluster Badges -->
        <g transform="translate(10, 26)">
          <!-- Cluster 1 -->
          <rect x="0" y="0" width="98" height="26" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="49" y="11" font-size="6.2" font-weight="700" fill="#1D4ED8" text-anchor="middle">1. Choline PL</text>
          <text x="49" y="20" font-size="5.2" fill="#1E40AF" text-anchor="middle">PC / SM / LPC</text>

          <!-- Cluster 2 -->
          <rect x="104" y="0" width="98" height="26" rx="2" fill="#EFF6FF" stroke="#BFDBFE"/>
          <text x="153" y="11" font-size="6.2" font-weight="700" fill="#1D4ED8" text-anchor="middle">2. Ethanolamine PL</text>
          <text x="153" y="20" font-size="5.2" fill="#1E40AF" text-anchor="middle">PE / LPE / Plasm</text>

          <!-- Cluster 3 -->
          <rect x="0" y="32" width="98" height="26" rx="2" fill="#F5F3FF" stroke="#DDD6FE"/>
          <text x="49" y="43" font-size="6.2" font-weight="700" fill="#7C3AED" text-anchor="middle">3. Acidic PL</text>
          <text x="49" y="52" font-size="5.2" fill="#6D28D9" text-anchor="middle">PI / PS / PG / PA</text>

          <!-- Cluster 4 -->
          <rect x="104" y="32" width="98" height="26" rx="2" fill="#F5F3FF" stroke="#DDD6FE"/>
          <text x="153" y="43" font-size="6.2" font-weight="700" fill="#7C3AED" text-anchor="middle">4. Ceramide</text>
          <text x="153" y="52" font-size="5.2" fill="#6D28D9" text-anchor="middle">Cer / CerP / Phytocer</text>

          <!-- Cluster 5 -->
          <rect x="0" y="64" width="98" height="26" rx="2" fill="#F0FDF4" stroke="#BBF7D0"/>
          <text x="49" y="75" font-size="6.2" font-weight="700" fill="#047857" text-anchor="middle">5. Complex Sphingo</text>
          <text x="49" y="84" font-size="5.2" fill="#065F46" text-anchor="middle">HexCer / Ganglioside</text>

          <!-- Cluster 6 -->
          <rect x="104" y="64" width="98" height="26" rx="2" fill="#F0FDF4" stroke="#BBF7D0"/>
          <text x="153" y="75" font-size="6.2" font-weight="700" fill="#047857" text-anchor="middle">6. Neutral Glycerol</text>
          <text x="153" y="84" font-size="5.2" fill="#065F46" text-anchor="middle">TG / DG / MG</text>

          <!-- Cluster 7 -->
          <rect x="0" y="96" width="98" height="26" rx="2" fill="#FFFBEB" stroke="#FDE68A"/>
          <text x="49" y="107" font-size="6.2" font-weight="700" fill="#D97706" text-anchor="middle">7. Glyco Glycerol</text>
          <text x="49" y="116" font-size="5.2" fill="#B45309" text-anchor="middle">MGDG / DGDG / SQDG</text>

          <!-- Cluster 8 -->
          <rect x="104" y="96" width="98" height="26" rx="2" fill="#FFFBEB" stroke="#FDE68A"/>
          <text x="153" y="107" font-size="6.2" font-weight="700" fill="#D97706" text-anchor="middle">8. FA &amp; OxFA</text>
          <text x="153" y="116" font-size="5.2" fill="#B45309" text-anchor="middle">Free FA / Oxylipin</text>

          <!-- Cluster 9 -->
          <rect x="0" y="128" width="98" height="26" rx="2" fill="#FEF2F2" stroke="#FECACA"/>
          <text x="49" y="139" font-size="6.2" font-weight="700" fill="#DC2626" text-anchor="middle">9. Conjugated</text>
          <text x="49" y="148" font-size="5.2" fill="#991B1B" text-anchor="middle">AcylCarn / CoQ / NAE</text>

          <!-- Cluster 10 -->
          <rect x="104" y="128" width="98" height="26" rx="2" fill="#FEF2F2" stroke="#FECACA"/>
          <text x="153" y="139" font-size="6.2" font-weight="700" fill="#DC2626" text-anchor="middle">10. Sterol</text>
          <text x="153" y="148" font-size="5.2" fill="#991B1B" text-anchor="middle">CE / Bile Acid / Sterol</text>
        </g>

        <!-- 4 Pillars of Physical Evidence -->
        <g transform="translate(10, 196)">
          <rect width="202" height="196" rx="3" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="101" y="16" font-size="7" font-weight="700" fill="#0F172A" text-anchor="middle">4 Pillars of Physical Evidence</text>
          
          <!-- Pillar 1 -->
          <rect x="8" y="24" width="186" height="36" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
          <text x="14" y="38" font-size="6.5" font-weight="700" fill="#1D4ED8">I. Headgroup Proof:</text>
          <text x="14" y="50" font-size="5.8" fill="#475569">Direct class diagnostic ion (e.g. 184.07)</text>

          <!-- Pillar 2 -->
          <rect x="8" y="66" width="186" height="36" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
          <text x="14" y="80" font-size="6.5" font-weight="700" fill="#047857">II. Dual Carboxylate Chains:</text>
          <text x="14" y="92" font-size="5.8" fill="#475569">[R1COO]⁻ + [R2COO]⁻ both confirmed</text>

          <!-- Pillar 3 -->
          <rect x="8" y="108" width="186" height="36" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
          <text x="14" y="122" font-size="6.5" font-weight="700" fill="#7C3AED">III. Closed Mass Conservation:</text>
          <text x="14" y="134" font-size="5.8" fill="#475569">m(R1) + m(R2) + m(Backbone) = Precursor</text>

          <!-- Pillar 4 -->
          <rect x="8" y="150" width="186" height="36" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
          <text x="14" y="164" font-size="6.5" font-weight="700" fill="#D97706">IV. Collision Energy Dynamics:</text>
          <text x="14" y="176" font-size="5.8" fill="#475569">Frag intensity matches CE calibration</text>
        </g>
      </g>
      <text x="125" y="452" font-size="7" fill="#64748B" text-anchor="middle">Physical evidence dossier passed to Court</text>
    </g>

    <!-- Flow Arrow d1 -> d2 -->
    <line x1="272" y1="260" x2="308" y2="260" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>
    <text x="290" y="254" font-size="7" font-weight="700" fill="#64748B" text-anchor="middle">Audit</text>

    <!-- Sub-Block 2: Constitutional Decision Courts (Flowchart Diamonds!) -->
    <g transform="translate(314, 36)">
      <rect width="360" height="466" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">2. Constitutional Decision Courts (Rules &amp; Diamonds)</text>
      
      <!-- Flowchart Canvas inside Court -->
      <g transform="translate(14, 30)">
        <rect width="332" height="402" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>

        <!-- Decision 1: Tier 1 Overrule Diamond -->
        <g transform="translate(166, 45)">
          <!-- Diamond Shape -->
          <polygon points="0,-24 85,0 0,24 -85,0" fill="#EFF6FF" stroke="#1D4ED8" stroke-width="1.5"/>
          <text x="0" y="-4" font-size="6.8" font-weight="700" fill="#1D4ED8" text-anchor="middle">Both chains confirmed &amp;</text>
          <text x="0" y="8" font-size="6.8" font-weight="700" fill="#1D4ED8" text-anchor="middle">Mass Balance closed?</text>

          <!-- Branch YES: Tier 1 Protection Law -->
          <line x1="85" y1="0" x2="115" y2="0" stroke="#047857" stroke-width="1.5" marker-end="url(#arr-green)"/>
          <text x="96" y="-5" font-size="6.5" font-weight="700" fill="#047857">Yes</text>
          
          <rect x="115" y="-18" width="46" height="36" rx="2" fill="#DCFCE7" stroke="#047857"/>
          <text x="138" y="-4" font-size="6.2" font-weight="700" fill="#047857" text-anchor="middle">Tier 1</text>
          <text x="138" y="8" font-size="5.5" font-weight="600" fill="#047857" text-anchor="middle">Protected</text>

          <!-- Branch NO: Downward arrow -->
          <line x1="0" y1="24" x2="0" y2="52" stroke="#DC2626" stroke-width="1.2" marker-end="url(#arr-coral)"/>
          <text x="6" y="40" font-size="6.5" font-weight="700" fill="#DC2626">No</text>
        </g>

        <!-- Down to Decision 2: 0.0000 Da Isobar Court -->
        <g transform="translate(166, 125)">
          <polygon points="0,-24 85,0 0,24 -85,0" fill="#FEF3C7" stroke="#D97706" stroke-width="1.5"/>
          <text x="0" y="-4" font-size="6.8" font-weight="700" fill="#B45309" text-anchor="middle">0.0000 Da Isobar Conflict?</text>
          <text x="0" y="8" font-size="6.8" font-weight="700" fill="#B45309" text-anchor="middle">(e.g. PE vs PC)</text>

          <!-- Branch YES: Resolve via headgroup ions -->
          <line x1="85" y1="0" x2="115" y2="0" stroke="#D97706" stroke-width="1.5" marker-end="url(#arr-amber)"/>
          <text x="96" y="-5" font-size="6.5" font-weight="700" fill="#D97706">Yes</text>

          <rect x="115" y="-22" width="46" height="44" rx="2" fill="#FFFBEB" stroke="#D97706"/>
          <text x="138" y="-9" font-size="6" font-weight="700" fill="#B45309" text-anchor="middle">Isobar Court</text>
          <text x="138" y="3" font-size="5.2" fill="#B45309" text-anchor="middle">140.01 (PE)</text>
          <text x="138" y="14" font-size="5.2" fill="#B45309" text-anchor="middle">vs 168.04 (PC)</text>

          <!-- Branch NO: Downward arrow -->
          <line x1="0" y1="24" x2="0" y2="52" stroke="#64748B" stroke-width="1.2" marker-end="url(#arr-slate)"/>
          <text x="6" y="40" font-size="6.5" fill="#64748B">No</text>
        </g>

        <!-- Down to Decision 3: sn-position Hierarchy Folding -->
        <g transform="translate(166, 205)">
          <polygon points="0,-24 85,0 0,24 -85,0" fill="#F3E8FF" stroke="#7C3AED" stroke-width="1.5"/>
          <text x="0" y="-4" font-size="6.8" font-weight="700" fill="#6D28D9" text-anchor="middle">sn-1 / sn-2 intensity</text>
          <text x="0" y="8" font-size="6.8" font-weight="700" fill="#6D28D9" text-anchor="middle">ratio &gt; 2.5 confirmed?</text>

          <!-- Branch YES: Molecular Species level -->
          <line x1="85" y1="0" x2="115" y2="0" stroke="#7C3AED" stroke-width="1.5" marker-end="url(#arr-purple)"/>
          <text x="96" y="-5" font-size="6.5" font-weight="700" fill="#7C3AED">Yes</text>

          <rect x="115" y="-18" width="46" height="36" rx="2" fill="#F5F3FF" stroke="#7C3AED"/>
          <text x="138" y="-4" font-size="6" font-weight="700" fill="#6D28D9" text-anchor="middle">sn-Defined</text>
          <text x="138" y="8" font-size="5.2" fill="#6D28D9" text-anchor="middle">16:0/18:1</text>

          <!-- Branch NO: Species Level Fold (Protection Law!) -->
          <line x1="-85" y1="0" x2="-115" y2="0" stroke="#047857" stroke-width="1.5" marker-end="url(#arr-green)"/>
          <text x="-98" y="-5" font-size="6.5" font-weight="700" fill="#047857">No</text>

          <rect x="-160" y="-18" width="45" height="36" rx="2" fill="#ECFDF5" stroke="#047857"/>
          <text x="-138" y="-4" font-size="5.8" font-weight="700" fill="#047857" text-anchor="middle">Species Fold</text>
          <text x="-138" y="8" font-size="5.2" font-weight="600" fill="#047857" text-anchor="middle">PC 16:0_18:1</text>
        </g>

        <!-- Down to Continuous Bayesian Probability -->
        <g transform="translate(16, 260)">
          <rect width="300" height="60" rx="3" fill="#F8FAFC" stroke="#E2E8F0"/>
          <text x="150" y="16" font-size="7" font-weight="700" fill="#0F172A" text-anchor="middle">Continuous Bayesian Evidence Scoring</text>
          
          <rect x="15" y="24" width="270" height="26" rx="2" fill="#FFFFFF" stroke="#CBD5E1"/>
          <text x="150" y="38" font-size="7" font-weight="700" fill="#1D4ED8" text-anchor="middle">P(Cand | MS2) = σ(w_phys · E_phys + w_GNN · s_C - Penalty_isobar)</text>
        </g>

        <!-- Confidence Grade Output Cards -->
        <g transform="translate(16, 332)">
          <rect width="300" height="58" rx="3" fill="#F1F5F9" stroke="#CBD5E1"/>
          <text x="150" y="14" font-size="7" font-weight="700" fill="#0F172A" text-anchor="middle">Confidence Grade Categorization (LIPID MAPS 2020)</text>

          <g transform="translate(10, 22)">
            <rect x="0" y="0" width="65" height="26" rx="2" fill="#DCFCE7" stroke="#16A34A"/>
            <text x="32" y="11" font-size="6.5" font-weight="800" fill="#15803D" text-anchor="middle">Grade A</text>
            <text x="32" y="20" font-size="5.2" fill="#15803D" text-anchor="middle">Both chains + HG</text>

            <rect x="71" y="0" width="65" height="26" rx="2" fill="#EFF6FF" stroke="#3B82F6"/>
            <text x="103" y="11" font-size="6.5" font-weight="800" fill="#1D4ED8" text-anchor="middle">Grade B</text>
            <text x="103" y="20" font-size="5.2" fill="#1D4ED8" text-anchor="middle">1 chain + HG</text>

            <rect x="142" y="0" width="65" height="26" rx="2" fill="#FEF3C7" stroke="#F59E0B"/>
            <text x="174" y="11" font-size="6.5" font-weight="800" fill="#B45309" text-anchor="middle">Grade C</text>
            <text x="174" y="20" font-size="5.2" fill="#B45309" text-anchor="middle">HG only / Sum</text>

            <rect x="213" y="0" width="67" height="26" rx="2" fill="#FEE2E2" stroke="#EF4444"/>
            <text x="246" y="11" font-size="6.5" font-weight="800" fill="#DC2626" text-anchor="middle">Grade D</text>
            <text x="246" y="20" font-size="5.2" fill="#DC2626" text-anchor="middle">Rejected Noise</text>
          </g>
        </g>
      </g>
      <text x="180" y="452" font-size="7" fill="#64748B" text-anchor="middle">Protects against over-annotation without position-specific fragment proof</text>
    </g>

    <!-- Flow Arrow d2 -> d3 -->
    <line x1="680" y1="260" x2="716" y2="260" stroke="#64748B" stroke-width="1.5" marker-end="url(#arr-slate)"/>
    <text x="698" y="254" font-size="7" font-weight="700" fill="#64748B" text-anchor="middle">Deliver</text>

    <!-- Sub-Block 3: LipidAgent Autonomous Verification & Mirror Plot -->
    <g transform="translate(722, 36)">
      <rect width="250" height="466" rx="4" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
      <text x="12" y="18" font-size="8.5" font-weight="700" fill="#0F172A">3. LipidAgent Autonomous Verification</text>
      
      <!-- Mirror Plot Graphic -->
      <g transform="translate(14, 30)">
        <rect width="222" height="402" rx="3" fill="#FFFFFF" stroke="#CBD5E1"/>
        <text x="111" y="16" font-size="7.5" font-weight="700" fill="#0F172A" text-anchor="middle">MS2 Mirror Plot &amp; Verifiable Claims</text>

        <!-- Mirror Plot Needle Graph -->
        <g transform="translate(14, 28)">
          <rect width="194" height="150" rx="2" fill="#F8FAFC" stroke="#E2E8F0"/>
          
          <!-- Center Zero Baseline -->
          <line x1="15" y1="75" x2="185" y2="75" stroke="#475569" stroke-width="1"/>
          <text x="185" y="72" font-size="6" fill="#475569" text-anchor="end">m/z</text>

          <!-- Upper Half: Experimental Spectrum -->
          <text x="20" y="15" font-size="6" font-weight="700" fill="#0F172A">Observed MS2</text>
          <line x1="50" y1="75" x2="50" y2="25" stroke="#1D4ED8" stroke-width="1.8"/>
          <text x="50" y="22" font-size="5.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">184.07</text>

          <line x1="105" y1="75" x2="105" y2="40" stroke="#047857" stroke-width="1.5"/>
          <text x="105" y="37" font-size="5.2" fill="#047857" text-anchor="middle">255.23</text>

          <line x1="120" y1="75" x2="120" y2="35" stroke="#047857" stroke-width="1.5"/>
          <text x="120" y="32" font-size="5.2" fill="#047857" text-anchor="middle">281.25</text>

          <line x1="165" y1="75" x2="165" y2="30" stroke="#DC2626" stroke-width="1.5"/>
          <text x="165" y="27" font-size="5.2" fill="#DC2626" text-anchor="middle">760.58</text>

          <!-- Lower Half: In-Silico Library Spectrum (Inverted) -->
          <text x="20" y="142" font-size="6" font-weight="700" fill="#7C3AED">Library Match</text>
          <line x1="50" y1="75" x2="50" y2="125" stroke="#1D4ED8" stroke-width="1.8"/>
          <text x="50" y="133" font-size="5.5" font-weight="700" fill="#1D4ED8" text-anchor="middle">184.07</text>

          <line x1="105" y1="75" x2="105" y2="110" stroke="#047857" stroke-width="1.5"/>
          <line x1="120" y1="75" x2="120" y2="115" stroke="#047857" stroke-width="1.5"/>

          <line x1="165" y1="75" x2="165" y2="120" stroke="#DC2626" stroke-width="1.5"/>

          <!-- Peak-to-peak alignment dashed connector -->
          <line x1="50" y1="25" x2="50" y2="125" stroke="#10B981" stroke-width="0.8" stroke-dasharray="1.5,1.5"/>
          <line x1="105" y1="40" x2="105" y2="110" stroke="#10B981" stroke-width="0.8" stroke-dasharray="1.5,1.5"/>
          <line x1="120" y1="35" x2="120" y2="115" stroke="#10B981" stroke-width="0.8" stroke-dasharray="1.5,1.5"/>
        </g>

        <!-- Final Certified Identification Badge -->
        <g transform="translate(14, 190)">
          <rect width="194" height="85" rx="3" fill="#ECFDF5" stroke="#059669" stroke-width="1.5"/>
          <text x="97" y="18" font-size="8.5" font-weight="800" fill="#047857" text-anchor="middle">FINAL ANNOTATION</text>
          <text x="97" y="35" font-size="10" font-weight="800" fill="#0F172A" text-anchor="middle">PC 16:0_18:1</text>
          
          <rect x="20" y="44" width="154" height="18" rx="2" fill="#DCFCE7"/>
          <text x="97" y="56" font-size="7" font-weight="700" fill="#047857" text-anchor="middle">Grade A (Both Chains + HG)</text>

          <text x="97" y="74" font-size="6" fill="#15803D" text-anchor="middle">Adduct: [M+H]+ | Δm = 0.8 ppm</text>
        </g>

        <!-- Provenance JSON Claims Card -->
        <g transform="translate(14, 285)">
          <rect width="194" height="105" rx="3" fill="#1E293B"/>
          <text x="12" y="16" font-size="6.8" font-weight="700" fill="#F8FAFC">Traceable Claims Provenance (JSON)</text>
          
          <text x="12" y="32" font-size="5.8" font-family="monospace" fill="#94A3B8">"identification": "PC 16:0_18:1",</text>
          <text x="12" y="44" font-size="5.8" font-family="monospace" fill="#94A3B8">"precursor_mz": 760.5851,</text>
          <text x="12" y="56" font-size="5.8" font-family="monospace" fill="#94A3B8">"delta_ppm": 0.82,</text>
          <text x="12" y="68" font-size="5.8" font-family="monospace" fill="#86EFAC">"headgroup_provenance": "184.074",</text>
          <text x="12" y="80" font-size="5.8" font-family="monospace" fill="#86EFAC">"chains_provenance": ["255.23", "281.25"],</text>
          <text x="12" y="92" font-size="5.8" font-family="monospace" fill="#38BDF8">"arbitrator_status": "TIER_1_LOCKED"</text>
        </g>
      </g>
      <text x="125" y="452" font-size="7" font-weight="600" fill="#047857" text-anchor="middle">Verifiable claim delivery via MCP &amp; REST API</text>
    </g>
  </g>
</svg>"""
    return svg

def generate_svg_and_png():
    svg_str = build_svg_flowchart()
    
    # Save SVG to software and artifact dir
    svg_path_soft = OUTPUT_DIR / "figure1_nature_style.svg"
    svg_path_art = ARTIFACT_DIR / "figure1_nature_style.svg"
    svg_path_soft.write_text(svg_str, encoding="utf-8")
    svg_path_art.write_text(svg_str, encoding="utf-8")
    print(f"Saved SVG to {svg_path_soft} and {svg_path_art}")

    # Render 300 DPI PNG via CairoSVG
    png_path_soft = OUTPUT_DIR / "figure1_nature_style.png"
    png_path_art = ARTIFACT_DIR / "figure1_nature_style.png"
    cairosvg.svg2png(bytestring=svg_str.encode("utf-8"), write_to=str(png_path_soft), dpi=300)
    cairosvg.svg2png(bytestring=svg_str.encode("utf-8"), write_to=str(png_path_art), dpi=300)
    print(f"Rendered 300 DPI PNG to {png_path_soft} and {png_path_art}")

def generate_pptx():
    prs = pptx.Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(15.6) # Portrait layout matching the Nature Figure 1 dimensions

    blank_layout = prs.slide_layouts[6]
    slide = prs.slides.add_slide(blank_layout)

    # Background
    bg = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0, Inches(13.333), Inches(15.6))
    bg.fill.solid()
    bg.fill.fore_color.rgb = RGBColor(255, 255, 255)
    bg.line.fill.background()

    # Title Box
    title_box = slide.shapes.add_textbox(Inches(0.3), Inches(0.2), Inches(12.7), Inches(0.5))
    tf = title_box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = "Fig. 1 | End-to-end multi-stage deterministic rule engine, relational GNN reranker, and universal evidence arbitrator for lipidomics."
    p.font.size = Pt(14)
    p.font.bold = True
    p.font.color.rgb = RGBColor(15, 23, 42)

    # Insert rendered high-res vector image as primary base slide
    png_path = OUTPUT_DIR / "figure1_nature_style.png"
    slide.shapes.add_picture(str(png_path), Inches(0.3), Inches(0.7), width=Inches(12.733))

    pptx_path_soft = OUTPUT_DIR / "figure1_nature_style.pptx"
    pptx_path_art = ARTIFACT_DIR / "figure1_nature_style.pptx"
    prs.save(str(pptx_path_soft))
    prs.save(str(pptx_path_art))
    print(f"Saved PPTX to {pptx_path_soft} and {pptx_path_art}")

if __name__ == "__main__":
    generate_svg_and_png()
    generate_pptx()
    print("All Nature figure deliverables successfully created!")
