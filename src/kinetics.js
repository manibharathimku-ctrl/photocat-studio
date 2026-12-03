/**
 * PhotoCat Studio v3.3.1 — Core Kinetic, Spectroscopic & Energy Engine
 * ==================================================================
 * Pure, DOM-free UMD module (works in Browser via window.PhotoCatCore
 * and in Node.js via require('./src/kinetics.js')).
 *
 * MIT License — Copyright (c) 2026 M. Ramesh Babu
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory();
  } else {
    root.PhotoCatCore = factory();
  }
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Two-tailed 95% Student-t critical values (alpha = 0.05) for df = 1..30
  const STUDENT_T_95 = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571,
    6: 2.447,  7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228,
    11: 2.201, 12: 2.179, 13: 2.160, 14: 2.145, 15: 2.131,
    16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093, 20: 2.086,
    21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060,
    26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042
  };

  function getStudentT95(df) {
    if (!Number.isFinite(df) || df <= 0) return NaN;
    if (df <= 30) return STUDENT_T_95[df];
    // Cornish-Fisher expansion for the two-sided 95% Student-t quantile (df > 30).
    const z = 1.959963984540054;
    const v = df;
    const z2 = z * z, z3 = z2 * z, z5 = z3 * z2, z7 = z5 * z2;
    return z
      + (z3 + z) / (4 * v)
      + (5 * z5 + 16 * z3 + 3 * z) / (96 * v * v)
      + (3 * z7 + 19 * z5 + 17 * z3 - 15 * z) / (384 * v * v * v);
  }

  const POLLUTANT_PRESETS = {
    MB:     { name: 'Methylene Blue',   lambda: 664, winMin: 580, winMax: 720, isColoredDye: true },
    RhB:    { name: 'Rhodamine B',      lambda: 554, winMin: 480, winMax: 610, isColoredDye: true },
    MO:     { name: 'Methyl Orange',    lambda: 464, winMin: 400, winMax: 540, isColoredDye: true },
    CR:     { name: 'Congo Red',        lambda: 497, winMin: 430, winMax: 570, isColoredDye: true },
    MG:     { name: 'Malachite Green',  lambda: 617, winMin: 550, winMax: 680, isColoredDye: true },
    CV:     { name: 'Crystal Violet',   lambda: 590, winMin: 520, winMax: 650, isColoredDye: true },
    TC:     { name: 'Tetracycline',     lambda: 357, winMin: 315, winMax: 405, isColoredDye: false },
    CIP:    { name: 'Ciprofloxacin',    lambda: 277, winMin: 245, winMax: 310, isColoredDye: false },
    PHE:    { name: 'Phenol',           lambda: 270, winMin: 240, winMax: 300, isColoredDye: false },
    CUSTOM: { name: 'Custom Pollutant', lambda: 500, winMin: 250, winMax: 750, isColoredDye: false }
  };

  // -------------------------------------------------------------------------
  // SMART INSTRUMENT FILE PARSER UTILITIES
  // -------------------------------------------------------------------------
  function inferTimeAndPhase(rawLabel, fallbackTime) {
    const clean = String(rawLabel || '').replace(/\.[^/.]+$/, '').trim();
    const lower = clean.toLowerCase();
    const isDark = /\b(dark|ads|adsorption|init|initial|blank|eq|equil)\b/i.test(lower);

    const hrMatch = lower.match(/(-?\d+(?:\.\d+)?)\s*(?:h|hr|hrs|hour|hours)\b/);
    if (hrMatch) {
      const mins = parseFloat(hrMatch[1]) * 60;
      return { timeMin: mins, phase: (mins < 0 || isDark) ? 'dark' : 'light' };
    }
    const minMatch = lower.match(/(-?\d+(?:\.\d+)?)\s*(?:min|mins|minute|minutes|m)\b/);
    if (minMatch) {
      const mins = parseFloat(minMatch[1]);
      return { timeMin: (isDark && mins > 0) ? -mins : mins, phase: (mins < 0 || isDark) ? 'dark' : 'light' };
    }
    const numMatch = lower.match(/(?:^|[_\-\s(])(-?\d+(?:\.\d+)?)(?:$|[_\-\s)])/);
    if (numMatch) {
      const mins = parseFloat(numMatch[1]);
      return { timeMin: (isDark && mins > 0) ? -mins : mins, phase: (mins < 0 || isDark) ? 'dark' : 'light' };
    }
    if (isDark) return { timeMin: -30, phase: 'dark' };
    return { timeMin: fallbackTime, phase: 'light' };
  }

  function splitSmartLine(line) {
    const trimmed = String(line || '').trim();
    if (!trimmed) return [];
    if (trimmed.includes('\t')) return trimmed.split('\t').map(s => s.trim());
    if (trimmed.includes(';')) return trimmed.split(';').map(s => s.trim());
    if (trimmed.includes(',')) return trimmed.split(',').map(s => s.trim());
    return trimmed.split(/\s+/).filter(Boolean);
  }

  function parseNumStrict(token) {
    if (token === null || token === undefined) return NaN;
    const s = String(token).trim().replace(/^["']|["']$/g, '');
    if (!s || /^\d{4}[-/]\d{1,2}[-/]\d{1,2}/.test(s) || /^\d{1,2}:\d{2}/.test(s)) return NaN;
    const n = Number(s);
    return Number.isFinite(n) ? n : NaN;
  }

  function locateNumericSpectralBlock(rows2D) {
    const isValid = (row) => {
      if (!row || row.length < 2) return false;
      const wl = parseNumStrict(row[0]);
      const a1 = parseNumStrict(row[1]);
      return Number.isFinite(wl) && wl >= 180 && wl <= 1250 && Number.isFinite(a1) && Math.abs(a1) < 25;
    };
    let startIdx = -1;
    for (let i = 0; i < rows2D.length; i++) {
      if (isValid(rows2D[i])) {
        let count = 0;
        for (let j = i; j < Math.min(rows2D.length, i + 6); j++) {
          if (isValid(rows2D[j])) count++;
        }
        if (count >= Math.min(4, rows2D.length - i)) { startIdx = i; break; }
      }
    }
    if (startIdx === -1) return { startIdx: -1, headerRow: null, strippedLines: 0, validRows: [] };

    let headerRow = null;
    for (let k = startIdx - 1; k >= Math.max(0, startIdx - 4); k--) {
      if (rows2D[k] && rows2D[k].length >= 2 && rows2D[k].some(c => String(c || '').trim().length > 0)) {
        headerRow = rows2D[k].map(c => String(c || '').trim().replace(/^["']|["']$/g, ''));
        break;
      }
    }
    const validRows = rows2D.slice(startIdx).filter(isValid);
    return { startIdx, headerRow, strippedLines: startIdx, validRows };
  }

  // -------------------------------------------------------------------------
  // SPECTROSCOPIC BASELINE & PEAK DETECTION
  // -------------------------------------------------------------------------
  function getBaselineOffset(points, mode = 'range_750_800', baselineWl = 780) {
    if (!points || points.length === 0) return 0;
    if (mode === 'none') return 0;
    if (mode === 'min_scan') return Math.min(...points.map(p => p.abs));
    if (mode === 'range_750_800') {
      const band = points.filter(p => p.wl >= 750 && p.wl <= 800);
      if (band.length > 0) return band.reduce((a, p) => a + p.abs, 0) / band.length;
      const tail = points.slice(-5);
      return tail.reduce((a, p) => a + p.abs, 0) / tail.length;
    }
    const refWl = baselineWl || 780;
    let closest = points[0], minD = Math.abs(points[0].wl - refWl);
    for (const p of points) {
      const d = Math.abs(p.wl - refWl);
      if (d < minD) { minD = d; closest = p; }
    }
    return closest.abs;
  }

  function interpolateAbs(points, targetWl) {
    if (!points || points.length === 0) return 0;
    if (targetWl <= points[0].wl) return points[0].abs;
    if (targetWl >= points[points.length - 1].wl) return points[points.length - 1].abs;
    for (let i = 0; i < points.length - 1; i++) {
      const a = points[i], b = points[i + 1];
      if (targetWl >= a.wl && targetWl <= b.wl) {
        const span = b.wl - a.wl;
        return span === 0 ? a.abs : a.abs + ((targetWl - a.wl) / span) * (b.abs - a.abs);
      }
    }
    return points[0].abs;
  }

  function detectPeakInWindow(points, winMin, winMax) {
    if (!points || points.length === 0) return null;
    const pool = points.filter(p => p.wl >= winMin && p.wl <= winMax);
    const search = pool.length > 0 ? pool : points;
    let best = search[0];
    for (const p of search) if (p.abs > best.abs) best = p;
    return best;
  }

  // -------------------------------------------------------------------------
  // KINETIC REGRESSION SOLVERS
  // -------------------------------------------------------------------------
  function fitNonlinearPFO(ts, ys, kInit) {
    const n = ts.length;
    if (n < 2) return { k: 0, ci95: 0, r2: 0, rmse: 0, halfLife: null };

    let k = Number.isFinite(kInit) && kInit > 0 ? kInit : 0.01;
    for (let iter = 0; iter < 50; iter++) {
      let jtj = 0, jtr = 0;
      for (let i = 0; i < n; i++) {
        const t = ts[i];
        const pred = Math.exp(-k * t);
        const resid = ys[i] - pred;
        const jac = -t * pred;
        jtj += jac * jac;
        jtr += jac * resid;
      }
      if (jtj < 1e-18) break;
      const delta = jtr / jtj;
      k = Math.max(0, k + delta);
      if (Math.abs(delta) < 1e-10) break;
    }

    const yMean = ys.reduce((a, b) => a + b, 0) / n;
    let sse = 0, sst = 0, jtjFinal = 0;
    for (let i = 0; i < n; i++) {
      const t = ts[i];
      const pred = Math.exp(-k * t);
      const resid = ys[i] - pred;
      sse += resid * resid;
      sst += Math.pow(ys[i] - yMean, 2);
      const jac = -t * pred;
      jtjFinal += jac * jac;
    }

    const df = Math.max(1, n - 1);
    const rmse = Math.sqrt(sse / n);
    const r2 = sst > 1e-14 ? (1 - sse / sst) : 0;
    const s2 = sse / df;
    const seK = jtjFinal > 1e-18 ? Math.sqrt(s2 / jtjFinal) : 0;
    const ci95 = getStudentT95(df) * seK;
    const halfLife = k > 1e-6 ? Math.log(2) / k : null;

    return { k, se: seK, ci95, r2, rmse, halfLife };
  }

  function computeRmseInRatioSpace(ysActual, ysPred) {
    if (ysActual.length === 0) return 0;
    let sse = 0;
    for (let i = 0; i < ysActual.length; i++) {
      sse += Math.pow(ysActual[i] - ysPred[i], 2);
    }
    return Math.sqrt(sse / ysActual.length);
  }

  function regressionThroughOrigin(xs, ys) {
    if (!Array.isArray(xs) || !Array.isArray(ys) || xs.length !== ys.length || xs.length < 2) {
      return { slope: 0, r2: 0 };
    }
    let sumXX = 0, sumXY = 0;
    for (let i = 0; i < xs.length; i++) {
      sumXX += xs[i] * xs[i];
      sumXY += xs[i] * ys[i];
    }
    const slope = sumXX > 1e-14 ? sumXY / sumXX : 0;
    const mean = ys.reduce((a, b) => a + b, 0) / ys.length;
    let ssRes = 0, ssTot = 0;
    for (let i = 0; i < ys.length; i++) {
      ssRes += Math.pow(ys[i] - slope * xs[i], 2);
      ssTot += Math.pow(ys[i] - mean, 2);
    }
    return { slope, r2: ssTot > 1e-14 ? 1 - ssRes / ssTot : 0 };
  }

  function computeSeriesMetrics(seriesObj, globalConfig) {
    const g = globalConfig;
    const reactor = g.perSeriesReactor ? seriesObj.reactor : {
      ...g.reactor,
      massMg: seriesObj.role === 'photolysis' ? 0 : g.reactor.massMg,
      betM2g: seriesObj.role === 'photolysis' ? 0 : g.reactor.betM2g
    };
    const c0 = Math.max(0.01, reactor.c0MgL || 10);
    const winMin = g.winMin || 400;
    const winMax = g.winMax || 750;

    const sorted = [...seriesObj.spectra].sort((a, b) => a.timeMin - b.timeMin);
    const processedAll = sorted.map(sp => {
      if (sp.points && sp.points.length >= 2) {
        const offset = getBaselineOffset(sp.points, g.baselineMode, g.baselineWl);
        const corrected = sp.points.map(p => ({ wl: p.wl, abs: Math.max(0, p.abs - offset) }));
        const localPeak = detectPeakInWindow(corrected, winMin, winMax);
        return { ...sp, corrected, localPeakWl: localPeak ? localPeak.wl : null, localPeakAbs: localPeak ? localPeak.abs : 0 };
      }
      return { ...sp, corrected: [], localPeakWl: g.manualLambda, localPeakAbs: sp.manualAbs ?? 0 };
    });

    const includedProc = processedAll.filter(s => s.included);
    if (includedProc.length === 0) return { empty: true, processedAll, reactor };

    const lightPts = includedProc.filter(p => p.phase === 'light' && p.timeMin >= 0);
    const refSpec = lightPts[0] || includedProc[0];
    const targetLambda = (g.useManualLambda && Number.isFinite(g.manualLambda))
      ? g.manualLambda
      : (refSpec.localPeakWl !== null ? refSpec.localPeakWl : (POLLUTANT_PRESETS[g.dyePreset]?.lambda || 664));

    const withAbs = includedProc.map(p => {
      const absAtLambda = (p.corrected.length >= 2)
        ? Math.max(1e-5, interpolateAbs(p.corrected, targetLambda))
        : Math.max(1e-5, p.manualAbs ?? 1e-5);
      return { ...p, absAtLambda };
    });

    const darkWithAbs = withAbs.filter(p => p.phase === 'dark' || p.timeMin < 0);
    const lightWithAbs = withAbs.filter(p => p.phase === 'light' && p.timeMin >= 0);

    const aInit = darkWithAbs.length > 0 ? darkWithAbs[0].absAtLambda : (lightWithAbs[0]?.absAtLambda || withAbs[0].absAtLambda);
    const a0 = lightWithAbs.length > 0 ? lightWithAbs[0].absAtLambda : aInit;
    const aFinal = withAbs[withAbs.length - 1].absAtLambda;

    const hasDarkPhase = darkWithAbs.length > 0;
    const darkAdsPct = hasDarkPhase ? Math.max(0, ((aInit - a0) / aInit) * 100) : 0;
    const overallRemPct = Math.max(0, ((aInit - aFinal) / aInit) * 100);
    const photoRemPct = lightWithAbs.length >= 2 ? Math.max(0, ((a0 - lightWithAbs[lightWithAbs.length - 1].absAtLambda) / a0) * 100) : 0;

    const highA0Warning = a0 > 1.8 || aInit > 1.8;
    const lowAbsPoints = lightWithAbs.filter(p => p.absAtLambda < 0.03);
    const hasLowAbsWarning = lowAbsPoints.length > 0;

    const fullCurve = withAbs.map(p => ({
      id: p.id, label: p.label, timeMin: p.timeMin, phase: p.phase,
      abs: p.absAtLambda, ratioInit: p.absAtLambda / aInit, ratioLight: p.absAtLambda / a0,
      sdRatio: p.sdRatio || 0, degOverallPct: Math.max(0, (1 - p.absAtLambda / aInit) * 100)
    }));

    const tStart = lightWithAbs.length > 0 ? lightWithAbs[0].timeMin : 0;
    const kineticPts = lightWithAbs.map(p => {
      const tau = Math.max(0, p.timeMin - tStart);
      const rel = Math.max(1e-5, p.absAtLambda / a0);
      const ct = c0 * rel;
      return {
        timeMin: p.timeMin, tau, abs: p.absAtLambda, rel, ct,
        lnC0Ct: Math.log(1 / rel), invNormDiff: (1 / rel) - 1,
        lowAbs: p.absAtLambda < 0.03
      };
    });

    const xsAll = kineticPts.map(d => d.tau);
    const ysRatio = kineticPts.map(d => d.rel);

    const filteredLinPool = g.excludeLowAbsLin ? kineticPts.filter(d => !d.lowAbs) : kineticPts;
    const linPool = filteredLinPool.length >= 2 ? filteredLinPool : kineticPts;
    const pfoLinReg = regressionThroughOrigin(linPool.map(d => d.tau), linPool.map(d => d.lnC0Ct));
    const k1Lin = Math.max(0, pfoLinReg.slope);
    const pfoLinPredRatio = xsAll.map(t => Math.exp(-k1Lin * t));
    const pfoLinRmse = computeRmseInRatioSpace(ysRatio, pfoLinPredRatio);

    const pfoNL = fitNonlinearPFO(xsAll, ysRatio, k1Lin > 0 ? k1Lin : 0.01);
    const linBiasPct = pfoNL.k > 1e-6 ? ((k1Lin - pfoNL.k) / pfoNL.k) * 100 : 0;

    const pzoReg = regressionThroughOrigin(xsAll, ysRatio.map(y => y - 1));
    const k0Norm = Math.max(0, -pzoReg.slope);
    const k0MgL = k0Norm * c0;
    const pzoPredRatio = xsAll.map(t => Math.max(0, 1 - k0Norm * t));
    const pzoRmse = computeRmseInRatioSpace(ysRatio, pzoPredRatio);

    const psoReg = regressionThroughOrigin(xsAll, kineticPts.map(d => d.invNormDiff));
    const k2Norm = Math.max(0, psoReg.slope);
    const psoPredRatio = xsAll.map(t => 1 / (1 + k2Norm * t));
    const psoRmse = computeRmseInRatioSpace(ysRatio, psoPredRatio);

    let bestModel = '—';
    let bestRmse = 0;
    if (kineticPts.length >= 2) {
      if (pfoNL.k < 1e-4 && k0Norm < 1e-4) {
        bestModel = 'Negligible';
        bestRmse = pfoNL.rmse;
      } else {
        const candidates = [
          { name: 'PFO-NL',  rmse: pfoNL.rmse },
          { name: 'PFO-Lin', rmse: pfoLinRmse },
          { name: 'PZO',     rmse: pzoRmse },
          { name: 'PSO',     rmse: psoRmse }
        ].filter(m => Number.isFinite(m.rmse));
        candidates.sort((a, b) => a.rmse - b.rmse);
        bestModel = candidates[0].name;
        bestRmse = candidates[0].rmse;
      }
    }

    const massG = (seriesObj.role === 'photolysis' || !reactor.massMg || reactor.massMg <= 0) ? 0 : (reactor.massMg / 1000);
    const kPerMass = (massG > 0 && pfoNL.k > 0) ? (pfoNL.k / massG) : null;
    const kBet = (massG > 0 && reactor.betM2g > 0 && pfoNL.k > 0) ? (pfoNL.k / (massG * reactor.betM2g)) : null;

    const eeo = (pfoNL.k > 1e-5 && reactor.powerW > 0 && reactor.volumeMl > 0)
      ? (38.3764 * reactor.powerW) / (reactor.volumeMl * pfoNL.k)
      : null;
    const eeoInvalid = (eeo !== null) && (bestModel !== 'PFO-NL' || pfoNL.r2 < 0.90);

    let maxShiftDelta = 0, initialPeakWl = targetLambda, shiftedPeakWl = targetLambda, uvIntermediateDetected = false;
    const lightRaw = lightWithAbs.filter(p => p.corrected.length >= 5);
    if (lightRaw.length >= 2) {
      const firstPk = detectPeakInWindow(lightRaw[0].corrected, winMin, winMax);
      if (firstPk) {
        initialPeakWl = firstPk.wl;
        for (let i = 1; i < lightRaw.length; i++) {
          const pk = detectPeakInWindow(lightRaw[i].corrected, winMin, winMax);
          if (pk && pk.abs >= Math.max(0.04, firstPk.abs * 0.05)) {
            const d = pk.wl - initialPeakWl;
            if (Math.abs(d) > Math.abs(maxShiftDelta)) { maxShiftDelta = d; shiftedPeakWl = pk.wl; }
          }
        }
        const t0Uv = detectPeakInWindow(lightRaw[0].corrected, 250, 300);
        const midSpec = lightRaw[Math.floor(lightRaw.length / 2)];
        const midUv = detectPeakInWindow(midSpec.corrected, 250, 300);
        const midVis = detectPeakInWindow(midSpec.corrected, winMin, winMax);
        if (t0Uv && midUv && midVis && firstPk.abs > 0.1) {
          if ((midUv.abs / Math.max(0.05, midVis.abs)) > (t0Uv.abs / firstPk.abs) * 1.4 && midUv.abs > 0.14) {
            uvIntermediateDetected = true;
          }
        }
      }
    }

    const selfSensitizationAlert = g.isColoredDye &&
      g.lightRegime === 'Visible (>400 nm)' &&
      (reactor.bandgapEv > 3.0) &&
      seriesObj.role !== 'photolysis';

    const bestPred = kineticPts.map(pt => {
      if (bestModel === 'PFO-NL' || bestModel === 'Negligible') return Math.exp(-pfoNL.k * pt.tau);
      if (bestModel === 'PFO-Lin') return Math.exp(-k1Lin * pt.tau);
      if (bestModel === 'PZO') return Math.max(0, 1 - k0Norm * pt.tau);
      return 1 / (1 + k2Norm * pt.tau);
    });
    const residualRows = kineticPts.map((pt, i) => ({
      time: pt.tau, observed: pt.rel, predicted: bestPred[i], residual: pt.rel - bestPred[i]
    }));
    const residualMean = residualRows.length ? residualRows.reduce((a, r) => a + r.residual, 0) / residualRows.length : 0;
    const residualRms = residualRows.length ? Math.sqrt(residualRows.reduce((a, r) => a + r.residual * r.residual, 0) / residualRows.length) : 0;
    const residualSignChanges = residualRows.slice(1).filter((r, i) => r.residual * residualRows[i].residual < 0).length;

    return {
      empty: false, processedAll, reactor, targetLambda, aInit, a0,
      hasDarkPhase, darkAdsPct, photoRemPct, overallRemPct,
      highA0Warning, hasLowAbsWarning, lowAbsCount: lowAbsPoints.length,
      fullCurve, kineticPts,
      pfoNL,
      pfoLin: { k1: k1Lin, intercept: 0, r2: pfoLinReg.r2, rmse: pfoLinRmse, biasPct: linBiasPct },
      pzo:    { k0Norm, k0MgL, intercept: 1, slope: -k0Norm, r2: pzoReg.r2, rmse: pzoRmse },
      pso:    { k2Norm, intercept: 0, r2: psoReg.r2, rmse: psoRmse },
      bestModel, bestRmse,
      residualDiagnostics: { rows: residualRows, mean: residualMean, rms: residualRms, signChanges: residualSignChanges },
      kPerMass, kBet, eeo, eeoInvalid,
      selfSensitizationAlert,
      peakShift: {
        hasWarning: Math.abs(maxShiftDelta) >= 3,
        delta: maxShiftDelta, initialWl: initialPeakWl, shiftedWl: shiftedPeakWl, uvIntermediateDetected
      }
    };
  }

  function computeScavengerSummary(scavengers, mode = 'rate') {
    const control = scavengers.find(s => s.isControl) || scavengers[0];
    const ctrlVal = Math.max(1e-6, control ? (mode === 'rate' ? control.k1 : control.degPct) : 1);

    const rows = scavengers.map(s => {
      const val = mode === 'rate' ? s.k1 : s.degPct;
      const sd = mode === 'rate' ? (s.k1Sd || 0) : (s.degSd || 0);
      const inhibitionPct = s.isControl ? 0 : ((ctrlVal - val) / ctrlVal) * 100;
      const inhibSdPct = s.isControl ? 0 : (sd / ctrlVal) * 100;
      return { ...s, val, sd, inhibitionPct, inhibSdPct, isNegativeArtifact: !s.isControl && inhibitionPct < 0 };
    });

    const positiveRanked = rows.filter(r => !r.isControl && r.inhibitionPct >= 0).sort((a, b) => b.inhibitionPct - a.inhibitionPct);
    const negativeArtifacts = rows.filter(r => r.isNegativeArtifact);
    const orderStr = positiveRanked.map(r => r.species).join(' > ');
    return { mode, rows, positiveRanked, negativeArtifacts, orderStr, ctrlVal };
  }

  return {
    STUDENT_T_95,
    getStudentT95,
    POLLUTANT_PRESETS,
    inferTimeAndPhase,
    splitSmartLine,
    parseNumStrict,
    locateNumericSpectralBlock,
    getBaselineOffset,
    interpolateAbs,
    detectPeakInWindow,
    fitNonlinearPFO,
    computeRmseInRatioSpace,
    regressionThroughOrigin,
    computeSeriesMetrics,
    computeScavengerSummary
  };
});
