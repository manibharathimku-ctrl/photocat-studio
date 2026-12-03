/**
 * PhotoCat Studio v3.3.1 — Automated Unit Test Suite
 * Uses Node.js built-in test runner (Node >= 18): `npm test` or `node --test`
 */
const test = require('node:test');
const assert = require('node:assert/strict');
const core = require('../src/kinetics.js');

function approxEqual(actual, expected, tol = 1e-6, label = '') {
  assert.ok(
    Number.isFinite(actual) && Math.abs(actual - expected) <= tol,
    `${label} expected ${expected} ± ${tol}, got ${actual}`
  );
}

function makeDefaultGlobal(overrides = {}) {
  return {
    dyePreset: 'MB',
    pollutantName: 'Methylene Blue',
    isColoredDye: true,
    winMin: 580,
    winMax: 720,
    useManualLambda: false,
    manualLambda: 664,
    baselineMode: 'range_750_800',
    baselineWl: 780,
    excludeLowAbsLin: true,
    perSeriesReactor: false,
    reactor: { powerW: 150, volumeMl: 100, massMg: 50, c0MgL: 10, betM2g: 50, bandgapEv: 3.2 },
    powerType: 'Lamp-Only Power',
    irradianceMwCm2: 100,
    lightRegime: 'Visible (>400 nm)',
    tocPct: null,
    codPct: null,
    scavengerMode: 'rate',
    ...overrides
  };
}

test('inferTimeAndPhase parses dark, minutes, hours, and negative times', () => {
  assert.deepEqual(core.inferTimeAndPhase('-30min_dark.csv', 0), { timeMin: -30, phase: 'dark' });
  assert.deepEqual(core.inferTimeAndPhase('dark_30min.csv', 0), { timeMin: -30, phase: 'dark' });
  assert.deepEqual(core.inferTimeAndPhase('0min.csv', 15), { timeMin: 0, phase: 'light' });
  assert.deepEqual(core.inferTimeAndPhase('1.5h.csv', 0), { timeMin: 90, phase: 'light' });
  assert.deepEqual(core.inferTimeAndPhase('sample_45m.txt', 0), { timeMin: 45, phase: 'light' });
});

test('locateNumericSpectralBlock strips commercial spectrophotometer metadata headers', () => {
  const raw = [
    'Shimadzu UVProbe Export',
    'Date: 2026-11-15',
    'Time: 10:42',
    'Wavelength(nm),0min,30min',
    '650,1.10,0.55',
    '660,1.40,0.70',
    '664,1.45,0.72',
    '670,1.25,0.62',
    '780,0.02,0.02'
  ].map(core.splitSmartLine);

  const parsed = core.locateNumericSpectralBlock(raw);
  assert.equal(parsed.strippedLines, 4);
  assert.deepEqual(parsed.headerRow, ['Wavelength(nm)', '0min', '30min']);
  assert.equal(parsed.validRows.length, 5);
});

test('fitNonlinearPFO recovers exact exponential rate constant with zero RMSE on noiseless data', () => {
  const kTrue = 0.025;
  const ts = [0, 15, 30, 45, 60, 90, 120];
  const ys = ts.map(t => Math.exp(-kTrue * t));
  const res = core.fitNonlinearPFO(ts, ys, 0.01);

  approxEqual(res.k, kTrue, 1e-10, 'k1_NL');
  approxEqual(res.rmse, 0, 1e-12, 'RMSE');
  approxEqual(res.r2, 1.0, 1e-12, 'R2');
  approxEqual(res.halfLife, Math.log(2) / kTrue, 1e-8, 'half-life');
});

test('computeSeriesMetrics handles non-zero light start time (tStart = 15 min) and dark adsorption', () => {
  const kTrue = 0.02;
  const spectra = [
    { id: 'd1', label: 'Dark -30m', timeMin: -30, phase: 'dark', included: true, sdRatio: 0, manualAbs: 1.50, points: [] },
    { id: 'l0', label: '0 min (excluded)', timeMin: 0, phase: 'light', included: false, sdRatio: 0, manualAbs: 1.35, points: [] },
    { id: 'l1', label: '15 min', timeMin: 15, phase: 'light', included: true, sdRatio: 0, manualAbs: 1.20, points: [] },
    { id: 'l2', label: '45 min', timeMin: 45, phase: 'light', included: true, sdRatio: 0, manualAbs: 1.20 * Math.exp(-kTrue * 30), points: [] },
    { id: 'l3', label: '75 min', timeMin: 75, phase: 'light', included: true, sdRatio: 0, manualAbs: 1.20 * Math.exp(-kTrue * 60), points: [] },
    { id: 'l4', label: '105 min', timeMin: 105, phase: 'light', included: true, sdRatio: 0, manualAbs: 1.20 * Math.exp(-kTrue * 90), points: [] }
  ];
  const series = { id: 's1', name: 'Test Oxide', role: 'active', reactor: {}, spectra };
  const out = core.computeSeriesMetrics(series, makeDefaultGlobal({ useManualLambda: true, manualLambda: 664 }));

  assert.equal(out.empty, false);
  assert.equal(out.hasDarkPhase, true);
  approxEqual(out.darkAdsPct, 20.0, 1e-6, 'darkAdsPct');
  approxEqual(out.pfoNL.k, kTrue, 1e-9, 'k1_NL with tStart=15');
  assert.equal(out.kineticPts[0].tau, 0);
  assert.equal(out.kineticPts[1].tau, 30);
});

test('computeSeriesMetrics selects PZO over PFO and flags E_EO caution for zero-order antibiotic decay', () => {
  const ts = [0, 15, 30, 45, 60, 75, 90];
  const spectra = ts.map((t, i) => ({
    id: `p_${i}`, label: `${t} min`, timeMin: t, phase: 'light', included: true, sdRatio: 0,
    manualAbs: 2.0 * (1 - 0.008 * t), // Exact zero-order, A0 = 2.0 > 1.8 AU
    points: []
  }));
  const series = { id: 's_tc', name: 'BiVO4', role: 'active', reactor: {}, spectra };
  const cfg = makeDefaultGlobal({
    dyePreset: 'TC', pollutantName: 'Tetracycline', isColoredDye: false,
    useManualLambda: true, manualLambda: 357,
    reactor: { powerW: 150, volumeMl: 100, massMg: 40, c0MgL: 25, betM2g: 60, bandgapEv: 2.45 }
  });
  const out = core.computeSeriesMetrics(series, cfg);

  assert.equal(out.bestModel, 'PZO');
  assert.equal(out.highA0Warning, true);
  assert.equal(out.selfSensitizationAlert, false);
  assert.equal(out.eeoInvalid, true);
  approxEqual(out.pzo.k0MgL, 25 * 0.008, 1e-9, 'PZO k0');
  approxEqual(out.residualDiagnostics.rms, 0, 1e-10, 'PZO residual RMS');
});

test('computeSeriesMetrics triggers visible-light dye self-sensitization and Beer-Lambert low-Abs guard', () => {
  const spectra = [
    { id: 't0', label: '0m', timeMin: 0, phase: 'light', included: true, manualAbs: 1.2, points: [] },
    { id: 't1', label: '30m', timeMin: 30, phase: 'light', included: true, manualAbs: 0.4, points: [] },
    { id: 't2', label: '60m', timeMin: 60, phase: 'light', included: true, manualAbs: 0.13, points: [] },
    { id: 't3', label: '120m', timeMin: 120, phase: 'light', included: true, manualAbs: 0.015, points: [] }
  ];
  const series = { id: 's_zno', name: 'ZnO', role: 'active', reactor: {}, spectra };
  const out = core.computeSeriesMetrics(series, makeDefaultGlobal({ useManualLambda: true, manualLambda: 664 }));

  assert.equal(out.selfSensitizationAlert, true);
  assert.equal(out.hasLowAbsWarning, true);
  assert.equal(out.lowAbsCount, 1);
  assert.ok(out.kBet > 0 && out.kPerMass > 0 && out.eeo > 0);
});

test('computeSeriesMetrics uses exponential predictions for Negligible and PFO-Lin residuals', () => {
  const spectra = [
    { id: 't0', label: '0m', timeMin: 0, phase: 'light', included: true, manualAbs: 1.0, points: [] },
    { id: 't1', label: '60m', timeMin: 60, phase: 'light', included: true, manualAbs: 0.998, points: [] },
    { id: 't2', label: '120m', timeMin: 120, phase: 'light', included: true, manualAbs: 0.996, points: [] }
  ];
  const blank = { id: 's_blk', name: 'Photolysis Blank', role: 'photolysis', reactor: {}, spectra };
  const out = core.computeSeriesMetrics(blank, makeDefaultGlobal({ useManualLambda: true, manualLambda: 664 }));

  assert.equal(out.bestModel, 'Negligible');
  assert.equal(out.kPerMass, null);
  assert.equal(out.kBet, null);
  assert.ok(out.residualDiagnostics.rms < 1e-3);
});

test('computeScavengerSummary preserves negative inhibition artifacts and ranks positive ROS correctly', () => {
  const scavs = [
    { id: 'c', agent: 'Control', species: 'Ref', k1: 0.025, k1Sd: 0.001, degPct: 95, degSd: 1, isControl: true },
    { id: '1', agent: 'IPA', species: '•OH', k1: 0.005, k1Sd: 0.0005, degPct: 45, degSd: 2, isControl: false },
    { id: '2', agent: 'p-BQ', species: '•O₂⁻', k1: 0.030, k1Sd: 0.001, degPct: 98, degSd: 1, isControl: false },
    { id: '3', agent: 'EDTA', species: 'h⁺', k1: 0.015, k1Sd: 0.001, degPct: 80, degSd: 1.5, isControl: false }
  ];
  const res = core.computeScavengerSummary(scavs, 'rate');

  assert.equal(res.orderStr, '•OH > h⁺');
  assert.equal(res.negativeArtifacts.length, 1);
  assert.equal(res.negativeArtifacts[0].agent, 'p-BQ');
  approxEqual(res.negativeArtifacts[0].inhibitionPct, -20.0, 1e-6, 'negative BQ inhibition');
});

test('getStudentT95 returns NaN for invalid df and matches Cornish-Fisher quantile for df > 30', () => {
  assert.ok(Number.isNaN(core.getStudentT95(0)));
  assert.ok(Number.isNaN(core.getStudentT95(-3)));
  approxEqual(core.getStudentT95(31), 2.03951345, 5e-6, 't95(31)');
  approxEqual(core.getStudentT95(35), 2.03010793, 5e-6, 't95(35)');
  approxEqual(core.getStudentT95(100), 1.98397152, 1e-6, 't95(100)');
});

test('fitNonlinearPFO allows honest negative R2 when constrained exponential fits poorly', () => {
  const ts = [0, 10, 20, 30];
  const ys = [1.0, 1.4, 1.8, 2.2]; // Increasing concentration cannot be fit by exp(-k*t), k >= 0
  const res = core.fitNonlinearPFO(ts, ys, 0.01);
  assert.equal(res.k, 0);
  assert.ok(res.r2 < 0, `Expected negative R2 for poor constrained fit, got ${res.r2}`);
});

test('computeSeriesMetrics falls back to full kineticPts when < 2 points exceed 0.03 AU', () => {
  const kTrue = 0.02;
  const spectra = [
    { id: 't0', label: '0m', timeMin: 0, phase: 'light', included: true, manualAbs: 0.025, points: [] },
    { id: 't1', label: '30m', timeMin: 30, phase: 'light', included: true, manualAbs: 0.025 * Math.exp(-kTrue * 30), points: [] },
    { id: 't2', label: '60m', timeMin: 60, phase: 'light', included: true, manualAbs: 0.025 * Math.exp(-kTrue * 60), points: [] }
  ];
  const series = { id: 's_dil', name: 'Ultra-Dilute Run', role: 'active', reactor: {}, spectra };
  const out = core.computeSeriesMetrics(series, makeDefaultGlobal({ useManualLambda: true, manualLambda: 664, excludeLowAbsLin: true }));

  assert.equal(out.hasLowAbsWarning, true);
  approxEqual(out.pfoLin.k1, kTrue, 1e-6, 'k1_lin fallback on ultra-dilute series');
  approxEqual(out.pfoNL.k, kTrue, 1e-6, 'k1_NL on ultra-dilute series');
});
