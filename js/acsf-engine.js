/*
 * aCSF calcium-fluoride equilibrium engine.
 *
 * Speciation and saturation indices follow USGS PHREEQC v3 with the
 * phreeqc.dat database (repos/phreeqc3/database/phreeqc.dat):
 *   - extended Debye-Huckel (WATEQ) activity coefficients where phreeqc.dat
 *     gives -gamma parameters, Davies equation otherwise, and
 *     log10(gamma) = 0.1 * I for uncharged species without -gamma
 *   - temperature dependence of log K from -analytic expressions or van 't Hoff
 *   - Fluorite: analytic 57.313 0 -3495 -22.714
 *   - Hydroxyapatite: log_k -3.421, delta_h -36.155 kcal (van 't Hoff)
 *
 * Input concentrations are treated as mol/kgw, the basis PHREEQC uses.
 * For dilute aCSF this is within a few tenths of a percent of mmol/L.
 *
 * Works in the browser (window.ACSF) and in Node (module.exports).
 */
(function (root) {
  'use strict';

  var LOG10 = Math.log(10);
  var R_KJ = 0.008314462618; // kJ / (mol K)
  var KCAL = 4.184;
  var AVOGADRO = 6.02214076e23;
  var PATM_BAR = 1.01325;

  // Fixed artificial CSF background, mmol/kgw.
  var BACKGROUND = { Na: 145, K: 3.0, Mg: 0.8, Cl: 125, C: 24, P: 0.5 };

  var DEFAULTS = { ca: 1.20, f: 0.05, ph: 7.32, temp: 37.0 };

  /*
   * Aqueous species. rxn lists reactants as written in phreeqc.dat
   * (species = sum of reactants). gamma: null => default rule.
   * dh: enthalpy in kJ/mol. analytic: coefficients A1..A6.
   */
  var SPECIES = [
    { name: 'H+', z: 1, g: [9, 0], rxn: {} },
    { name: 'OH-', z: -1, g: [3.5, 0], rxn: { OH: 1 }, logk: -14, analytic: [293.29227, 0.1360833, -10576.913, -123.73158, 0, -6.996455e-5], water: 1 },
    { name: 'Na+', z: 1, g: [4.08, 0.082], rxn: { Na: 1 } },
    { name: 'K+', z: 1, g: [3.5, 0.015], rxn: { K: 1 } },
    { name: 'Mg+2', z: 2, g: [5.5, 0.2], rxn: { Mg: 1 } },
    { name: 'Ca+2', z: 2, g: [5, 0.165], rxn: { Ca: 1 } },
    { name: 'Cl-', z: -1, g: [3.63, 0.017], rxn: { Cl: 1 } },
    { name: 'CO3-2', z: -2, g: [5.4, 0], rxn: { C: 1 } },
    { name: 'PO4-3', z: -3, g: [4, 0], rxn: { P: 1 } },
    { name: 'F-', z: -1, g: [3.5, 0], rxn: { F: 1 } },

    { name: 'HCl', z: 0, g: [0, 0.4256], rxn: { H: 1, Cl: 1 }, analytic: [0.334, -2.684e-3, 1.015] },
    { name: 'HCO3-', z: -1, g: [5.4, 7.8e-3], rxn: { C: 1, H: 1 }, analytic: [107.8871, 0.03252849, -5151.79, -38.92561, 563713.9] },
    { name: 'CO2', z: 0, g: [0, 0.066], rxn: { C: 1, H: 2 }, analytic: [464.1965, 0.09344813, -26986.16, -165.75951, 2248628.9], water: -1 },
    { name: '(CO2)2', z: 0, g: [0, 0.066], basis: ['CO2', 'CO2'], rxn: { C: 2, H: 4 }, analytic: [27.623, -3.834e-2, -5361], water: -2, fromCO2: true },
    { name: 'HPO4-2', z: -2, g: [5, 0], rxn: { P: 1, H: 1 }, logk: 12.346, dh: -3.53 * KCAL },
    { name: 'H2PO4-', z: -1, g: [5.4, 0], rxn: { P: 1, H: 2 }, logk: 19.553, dh: -4.52 * KCAL },
    { name: 'H3PO4', z: 0, g: null, rxn: { P: 1, H: 3 }, logk: 21.721, dh: -10.1 },
    { name: 'HF', z: 0, g: null, rxn: { H: 1, F: 1 }, analytic: [-2.033, 0.012645, 429.01] },
    { name: 'HF2-', z: -1, g: null, rxn: { H: 1, F: 2 }, logk: 3.76, dh: 4.55 * KCAL },

    { name: 'CaOH+', z: 1, g: null, rxn: { Ca: 1 }, logk: -12.78, hplus: -1, water: 1 },
    { name: 'CaCO3', z: 0, g: null, rxn: { Ca: 1, C: 1 }, analytic: [-1228.732, -0.29944, 35512.75, 485.818] },
    { name: 'CaHCO3+', z: 1, g: [6, 0], rxn: { Ca: 1, C: 1, H: 1 }, analytic: [56.273, -4.1779e-2, -11194] },
    { name: 'CaPO4-', z: -1, g: [5.4, 0], rxn: { Ca: 1, P: 1 }, logk: 6.459, dh: 3.1 * KCAL },
    { name: 'CaHPO4', z: 0, g: null, basis: ['HPO4'], rxn: { Ca: 1, P: 1, H: 1 }, logk: 2.739, dh: 3.3 * KCAL },
    { name: 'CaH2PO4+', z: 1, g: [5.4, 0], basis: ['H2PO4'], rxn: { Ca: 1, P: 1, H: 2 }, logk: 1.408, dh: 3.4 * KCAL },

    { name: 'MgOH+', z: 1, g: [6.5, 0], rxn: { Mg: 1 }, logk: -11.44, dh: 15.952 * KCAL, hplus: -1, water: 1 },
    { name: 'MgCO3', z: 0, g: null, rxn: { Mg: 1, C: 1 }, analytic: [0.991, 0.00667] },
    { name: 'MgHCO3+', z: 1, g: [4, 0], rxn: { Mg: 1, H: 1, C: 1 }, analytic: [48.6721, 0.03252849, -2614.335, -18.00263, 563713.9] },
    { name: 'MgPO4-', z: -1, g: [5.4, 0], rxn: { Mg: 1, P: 1 }, logk: 6.589, dh: 3.1 * KCAL },
    { name: 'MgHPO4', z: 0, g: null, basis: ['HPO4'], rxn: { Mg: 1, P: 1, H: 1 }, logk: 2.87, dh: 3.3 * KCAL },
    { name: 'MgH2PO4+', z: 1, g: [5.4, 0], basis: ['H2PO4'], rxn: { Mg: 1, P: 1, H: 2 }, logk: 1.513, dh: 3.4 * KCAL },
    { name: 'MgF+', z: 1, g: [4.5, 0], rxn: { Mg: 1, F: 1 }, logk: 1.82, dh: 3.2 * KCAL },

    { name: 'NaHCO3', z: 0, g: [0, 0.151], basis: ['HCO3'], rxn: { Na: 1, C: 1, H: 1 }, analytic: [-3.589, 7.94e-3, 273] },
    { name: 'NaHPO4-', z: -1, g: [5.4, 0], basis: ['HPO4'], rxn: { Na: 1, P: 1, H: 1 }, logk: 0.29 },
    { name: 'NaF', z: 0, g: [0, 0.2], rxn: { Na: 1, F: 1 }, analytic: [-5, 1.159e-2, -250] },

    { name: 'KF', z: 0, g: [0, -6.3e-3], rxn: { K: 1, F: 1 }, analytic: [-1.568, 5.87e-3, -234.6] },
    { name: 'KHCO3', z: 0, g: [0, 0.172], basis: ['HCO3'], rxn: { K: 1, C: 1, H: 1 }, logk: -0.266, dh: 3.43 },
    { name: 'KHPO4-', z: -1, g: [5.4, 0], basis: ['HPO4'], rxn: { K: 1, P: 1, H: 1 }, logk: 0.29 }
  ];

  // Elements balanced by adjusting the free master species.
  var MASTERS = ['Na', 'K', 'Mg', 'Ca', 'Cl', 'C', 'P', 'F'];

  function densityWater(tc) {
    // Wagner and Pruss, 2002, saturation-line density, kg/m3 (PHREEQC calc_rho_0).
    var T = tc + 273.15;
    var Tc = 647.096, th = 1 - T / Tc;
    return 322.0 * (1.0 + 1.99274064 * Math.pow(th, 1 / 3) + 1.09965342 * Math.pow(th, 2 / 3)
      - 0.510839303 * Math.pow(th, 5 / 3) - 1.75493479 * Math.pow(th, 16 / 3)
      - 45.5170352 * Math.pow(th, 43 / 3) - 6.7469445e5 * Math.pow(th, 110 / 3));
  }

  function debyeHuckel(tc) {
    // Bradley and Pitzer, 1979 dielectric constant; PHREEQC calc_dielectrics at 1 atm.
    var T = tc + 273.15;
    var pa = 1.0;
    var d1000 = 3.4279e2 * Math.exp(T * (-5.0866e-3 + T * 9.469e-7));
    var c = -2.0525 + 3.1159e3 / (-1.8289e2 + T);
    var b = -8.0325e3 + 4.2142e6 / T + 4.2142e0 * T;
    var pb = pa * PATM_BAR;
    var eps = d1000 + c * Math.log((b + pb) / (b + 1e3));
    var e2 = 1.671008e-3 / (eps * T);
    var rho = densityWater(tc);
    // Computed in 1/cm; /sqrt(1000) reconciles the density units, then 1e-8 converts to 1/Angstrom.
    var DH_B = Math.sqrt(8 * Math.PI * AVOGADRO * e2 * rho / 1e3) / Math.sqrt(1000) * 1e-8;
    var DH_A = DH_B * 1e8 * e2 / (2 * LOG10);
    return { A: DH_A, B: DH_B };
  }

  function logKAt(sp, TK) {
    if (sp.analytic) {
      var a = sp.analytic;
      var A = function (i) { return a[i] || 0; };
      return A(0) + A(1) * TK + A(2) / TK + A(3) * Math.log10(TK) + A(4) / (TK * TK) + A(5) * TK * TK;
    }
    var lk = sp.logk || 0;
    if (sp.dh) {
      lk -= sp.dh * (298.15 - TK) / (LOG10 * TK * R_KJ * 298.15);
    }
    return lk;
  }

  function logGamma(sp, I, dh) {
    var sqrtI = Math.sqrt(I);
    if (sp.g) {
      if (sp.g[0] === 0 && sp.z === 0) return sp.g[1] * I; // uncharged with -gamma
      return -dh.A * sqrtI * sp.z * sp.z / (1 + sp.g[0] * dh.B * sqrtI) + sp.g[1] * I;
    }
    if (sp.z === 0) return 0.1 * I;
    return -sp.z * sp.z * dh.A * (sqrtI / (1 + sqrtI) - 0.3 * I);
  }

  function solve(caMmol, fMgL, ph, tempC) {
    var TK = tempC + 273.15;
    var dh = debyeHuckel(tempC);
    var totals = {
      Na: BACKGROUND.Na * 1e-3,
      K: BACKGROUND.K * 1e-3,
      Mg: BACKGROUND.Mg * 1e-3,
      Ca: caMmol * 1e-3,
      Cl: BACKGROUND.Cl * 1e-3,
      C: BACKGROUND.C * 1e-3,
      P: BACKGROUND.P * 1e-3,
      F: Math.max(fMgL, 0) / (18.9984 * 1000)
    };

    var ligandK = {
      HCO3: logKAt({ analytic: [107.8871, 0.03252849, -5151.79, -38.92561, 563713.9] }, TK),
      HPO4: logKAt({ logk: 12.346, dh: -3.53 * KCAL }, TK),
      H2PO4: logKAt({ logk: 19.553, dh: -4.52 * KCAL }, TK),
      CO2: logKAt({ analytic: [464.1965, 0.09344813, -26986.16, -165.75951, 2248628.9] }, TK)
    };
    // Reactions written in phreeqc.dat with HCO3-, HPO4-2, H2PO4- or CO2 are
    // rewritten onto the master species CO3-2 and PO4-3.
    var logK = SPECIES.map(function (sp) {
      var lk = logKAt(sp, TK);
      if (sp.basis) sp.basis.forEach(function (bname) { lk += ligandK[bname]; });
      return lk;
    });
    var laH = -ph; // pH = -log10(activity of H+)

    // Free master molalities, log10.
    var lm = {};
    MASTERS.forEach(function (m) { lm[m] = Math.log10(Math.max(totals[m], 1e-18)); });
    // Start carbonate and phosphate near their protonated forms so the first
    // mass-balance step does not overshoot at lower pH.
    var kHCO3 = logKAt({ analytic: [107.8871, 0.03252849, -5151.79, -38.92561, 563713.9] }, TK);
    var kHPO4 = logKAt({ logk: 12.346, dh: -3.53 * KCAL }, TK);
    var kH2PO4 = logKAt({ logk: 19.553, dh: -4.52 * KCAL }, TK);
    if (totals.C > 0) lm.C = Math.log10(totals.C) - kHCO3 - laH;
    if (totals.P > 0) {
      var share = 1 + Math.pow(10, kH2PO4 - kHPO4 + laH);
      lm.P = Math.log10(totals.P) - kHPO4 - laH - Math.log10(share);
    }

    var I = 0.15;
    var lg = [];
    var mol = [];
    var la = {};
    var aw = 1;

    function speciesState() {
      lg = SPECIES.map(function (sp) { return logGamma(sp, I, dh); });
      la = { H: laH };
      // master activities
      var masterSpecies = { Na: 'Na+', K: 'K+', Mg: 'Mg+2', Ca: 'Ca+2', Cl: 'Cl-', C: 'CO3-2', P: 'PO4-3', F: 'F-' };
      MASTERS.forEach(function (m) {
        var idx = indexOf(masterSpecies[m]);
        la[m] = lm[m] + lg[idx];
      });
      mol = SPECIES.map(function (sp, i) {
        if (isMaster(sp)) return Math.pow(10, lm[masterOf(sp)]);
        if (sp.name === 'H+') return Math.pow(10, laH - lg[i]);
        if (sp.name === 'OH-') {
          // H2O = OH- + H+
          return Math.pow(10, logK[i] + Math.log10(aw) - laH - lg[i]);
        }
        var s = logK[i];
        for (var k in sp.rxn) {
          if (k === 'OH') continue;
          s += sp.rxn[k] * la[k];
        }
        if (sp.hplus) s += sp.hplus * la.H; // H+ released on product side
        if (sp.water) s += sp.water * Math.log10(aw);
        s -= lg[i];
        return Math.pow(10, s);
      });
    }

    var index = {};
    SPECIES.forEach(function (sp, i) { index[sp.name] = i; });
    function indexOf(n) { return index[n]; }
    function isMaster(sp) {
      return ['Na+', 'K+', 'Mg+2', 'Ca+2', 'Cl-', 'CO3-2', 'PO4-3', 'F-'].indexOf(sp.name) >= 0;
    }
    function masterOf(sp) {
      return { 'Na+': 'Na', 'K+': 'K', 'Mg+2': 'Mg', 'Ca+2': 'Ca', 'Cl-': 'Cl', 'CO3-2': 'C', 'PO4-3': 'P', 'F-': 'F' }[sp.name];
    }

    function elementTotals() {
      var t = { Na: 0, K: 0, Mg: 0, Ca: 0, Cl: 0, C: 0, P: 0, F: 0 };
      SPECIES.forEach(function (sp, i) {
        var m = mol[i];
        for (var k in sp.rxn) {
          if (k === 'H' || k === 'OH') continue;
          t[k] += sp.rxn[k] * m;
        }
      });
      return t;
    }

    function ionicStrength() {
      var mu = 0;
      SPECIES.forEach(function (sp, i) { mu += 0.5 * mol[i] * sp.z * sp.z; });
      // H+ molality
      var gH = Math.pow(10, logGamma(SPECIES[0], I, dh));
      mu += 0.5 * Math.pow(10, laH) / gH;
      return mu;
    }

    for (var iter = 0; iter < 2000; iter++) {
      speciesState();
      var t = elementTotals();
      var maxErr = 0;
      MASTERS.forEach(function (m) {
        if (totals[m] <= 0) return;
        var ratio = totals[m] / t[m];
        if (!isFinite(ratio) || ratio <= 0) return;
        maxErr = Math.max(maxErr, Math.abs(Math.log(ratio)));
        // Damped successive substitution keeps low-pH, low-Ca cases from oscillating.
        var step = Math.log10(ratio);
        if (step > 1) step = 1;
        if (step < -1) step = -1;
        lm[m] += 0.5 * step;
      });
      var mu = ionicStrength();
      maxErr = Math.max(maxErr, Math.abs(mu - I) / Math.max(I, 1e-6));
      I = 0.5 * I + 0.5 * mu;
      // water activity from osmotic approximation: ln(aw) = -sum(m)/55.508
      var sumM = 0;
      mol.forEach(function (v) { sumM += v; });
      aw = Math.exp(-sumM / 55.508437);
      if (maxErr < 1e-12) break;
    }
    speciesState();
    I = ionicStrength();
    speciesState();

    function act(name) {
      var i = index[name];
      return mol[i] * Math.pow(10, lg[i]);
    }

    // Fluorite: CaF2 = Ca+2 + 2 F-
    var logKFluorite = logKAt({ analytic: [57.313, 0, -3495, -22.714] }, TK);
    var logIAPFluorite = Math.log10(act('Ca+2')) + 2 * Math.log10(act('F-'));
    var siFluorite = totals.F > 0 ? logIAPFluorite - logKFluorite : -Infinity;

    // Hydroxyapatite: Ca5(PO4)3OH + 4 H+ = H2O + 3 HPO4-2 + 5 Ca+2
    var logKHAP = logKAt({ logk: -3.421, dh: -36.155 * KCAL }, TK);
    var logIAPHAP = Math.log10(aw) + 3 * Math.log10(act('HPO4-2')) + 5 * Math.log10(act('Ca+2')) - 4 * laH;
    var siHAP = logIAPHAP - logKHAP;

    return {
      caMmol: caMmol,
      fMgL: fMgL,
      fUmol: fMgL * 1000 / 18.9984,
      ph: ph,
      tempC: tempC,
      ionicStrength: I,
      activityWater: aw,
      logIAPFluorite: logIAPFluorite,
      logKFluorite: logKFluorite,
      siFluorite: siFluorite,
      logIAPHAP: logIAPHAP,
      logKHAP: logKHAP,
      siHAP: siHAP,
      statusFluorite: statusOf(siFluorite),
      statusHAP: statusOf(siHAP),
      activity: { Ca: act('Ca+2'), F: act('F-'), HPO4: act('HPO4-2') }
    };
  }

  function statusOf(si) {
    if (!isFinite(si)) return 'UNDERSATURATED';
    if (si < -0.1) return 'UNDERSATURATED';
    if (si > 0.1) return 'SUPERSATURATED';
    return 'EQUILIBRIUM';
  }

  function normalize(caMmol, fMgL, ph, tempC) {
    return {
      ca: Number(caMmol).toFixed(2),
      f: Number(fMgL).toFixed(2),
      ph: Number(ph).toFixed(2),
      temp: Number(tempC).toFixed(1)
    };
  }

  function cacheKey(caMmol, fMgL, ph, tempC) {
    var n = normalize(caMmol, fMgL, ph, tempC);
    var s = 'ca=' + n.ca + '|f=' + n.f + '|ph=' + n.ph + '|t=' + n.temp;
    // FNV-1a 32-bit, shown as a short hex id.
    var h = 0x811c9dc5;
    for (var i = 0; i < s.length; i++) {
      h ^= s.charCodeAt(i);
      h = Math.imul(h, 0x01000193) >>> 0;
    }
    return { key: s, hash: ('00000000' + h.toString(16)).slice(-8) };
  }

  var api = {
    BACKGROUND: BACKGROUND,
    DEFAULTS: DEFAULTS,
    solve: solve,
    statusOf: statusOf,
    cacheKey: cacheKey,
    normalize: normalize,
    debyeHuckel: debyeHuckel
  };

  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  root.ACSF = api;
})(typeof window !== 'undefined' ? window : globalThis);
