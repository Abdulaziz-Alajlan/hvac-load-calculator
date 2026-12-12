/* MECH 410 load calculator - JavaScript port of the group's MATLAB code
   (hvac_solar, hvac_surface_flux, hvac_loads, hvac_heating_design).
   Same method: 21st-day design day, ASHRAE clear-sky sun at mid-hour,
   exterior surface heat balance + explicit finite-difference wall conduction,
   windows U*A*dT + angle-dependent SHGC, crack-method infiltration,
   people / lights / equipment.  Extra: the building can be rotated. */
(function (root) {
  'use strict';
  var HFG = 2.444e6, CPA = 1006, CPV = 1860, RA = 287.055, SIG = 5.67e-8;
  var X81 = [87, 92, 96, 99, 100, 98, 93, 84, 71, 56, 39, 23, 11, 3, 0, 3, 10, 21, 34, 47, 58, 68, 76, 82];
  // Table 7-2: EoT (min), declination (deg), A (W/m2), B, C
  var T72 = [[-11.2, -20.2, 1202, 0.141, 0.103], [-13.9, -10.8, 1187, 0.142, 0.104],
             [-7.5, 0, 1164, 0.149, 0.109], [1.1, 11.6, 1130, 0.164, 0.120],
             [3.3, 20.0, 1106, 0.177, 0.130], [-1.4, 23.45, 1092, 0.185, 0.137],
             [-6.2, 20.6, 1093, 0.186, 0.138], [-2.4, 12.3, 1107, 0.182, 0.134],
             [7.5, 0, 1136, 0.165, 0.121], [15.4, -10.5, 1166, 0.152, 0.111],
             [13.8, -19.8, 1190, 0.142, 0.106], [1.6, -23.45, 1204, 0.141, 0.103]];
  var FACES = ['N', 'E', 'S', 'W'], BASE = { N: 0, E: 90, S: 180, W: 270 };
  var D2R = Math.PI / 180;

  function psych(t, rh, p) {
    var T = t + 273.15;
    var pws = Math.exp(-5.8002206e3 / T + 1.3914993 - 4.8640239e-2 * T + 4.1764768e-5 * T * T
                       - 1.4452093e-8 * T * T * T + 6.5459673 * Math.log(T));
    var pw = rh / 100 * pws;
    return { W: 0.621945 * pw / (p - pw), pws: pws };
  }
  function wFromWb(t, twb, p) {
    var Ws = psych(twb, 100, p).W;
    var W = ((2501 - 2.326 * twb) * Ws - 1.006 * (t - twb)) / (2501 + 1.86 * t - 4.186 * twb);
    return Math.max(W, 1e-5);
  }
  function rhOf(t, W, p) {
    var pws = psych(t, 100, p).pws, pw = W * p / (0.621945 + W);
    return Math.min(100, Math.round(100 * pw / pws));
  }
  function angDiff(a, b) { return Math.abs(((a - b + 180) % 360 + 360) % 360 - 180); }
  function interp(xs, ys, x) {
    if (x <= xs[0]) return ys[0];
    for (var i = 1; i < xs.length; i++) if (x <= xs[i]) return ys[i - 1] + (ys[i] - ys[i - 1]) * (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
    return ys[ys.length - 1];
  }

  // site record from NOAA-style design values (F, mph) -> calculator inputs
  function siteFromEWD(s) {
    if (s.si) return s.si;
    var p = s.pin * 3386.39;
    var f2c = function (f) { return (f - 32) / 1.8; };
    var r1 = function (x) { return Math.round(x * 10) / 10; };
    var tc = f2c(s.cool[0]), twc = f2c(s.cool[1]), DR = s.cool[2] / 1.8;
    var th = f2c(s.heat[0]), twh = f2c(s.heat[1]);
    var Wc = wFromWb(tc, twc, p), Wh = wFromWb(th, twh, p);
    return {
      lat: s.lat, lon: s.lon, lon_std: s.lon_std, p_atm: Math.round(p), month: s.month || 7,
      t_d: r1(tc), DR: r1(DR), rh_max: rhOf(tc - DR, Wc, p), rh_min: rhOf(tc, Wc, p),
      wind: r1(s.cool[3] * 0.44704), wind_dir: s.cool[4],
      heat: { t_o: r1(th), rh_o: rhOf(th, Wh, p), wind: r1(s.heat[2] * 0.44704), wind_dir: s.heat[3] }
    };
  }

  function weather(S) {
    var wx = [];
    for (var h = 0; h < 24; h++) {
      wx.push({ T: S.t_d - S.DR * X81[h] / 100, RH: S.rh_min + (S.rh_max - S.rh_min) * X81[h] / 100,
                V: S.wind, D: S.wind_dir });
    }
    return wx;
  }

  // clear-sky solar on 4 vertical faces with compass azimuths az[] (deg from N) and the roof
  function solar(S, az, rho_g) {
    var c = T72[S.month - 1], eot = c[0], decl = c[1] * D2R, A = c[2], B = c[3], C = c[4];
    var lat = S.lat * D2R, out = { tot: [], dir: [], dif: [], cosz: [], beta: [], azi: [] };
    var psi = az.map(function (a) { return (a - 180) * D2R; });
    for (var h = 1; h <= 24; h++) {
      var tot = [0, 0, 0, 0, 0], dir = [0, 0, 0, 0, 0], dif = [0, 0, 0, 0, 0], cz = [0, 0, 0, 0, 0];
      var lst = (h - 0.5) + eot / 60 + (S.lon - S.lon_std) / 15;
      var H = 15 * (lst - 12) * D2R;
      var sinb = Math.cos(lat) * Math.cos(decl) * Math.cos(H) + Math.sin(lat) * Math.sin(decl);
      var beta = 0, azi = null;
      if (sinb > 0) {
        beta = Math.asin(sinb);
        var GND = A * Math.exp(-B / sinb);
        var phi = Math.atan2(Math.cos(decl) * Math.sin(H), Math.sin(lat) * Math.cos(decl) * Math.cos(H) - Math.cos(lat) * Math.sin(decl));
        var GdH = C * GND, GtH = GND * sinb + GdH;
        azi = (phi / D2R + 180) % 360;                 // compass bearing of the sun (deg from N)
        for (var k = 0; k < 4; k++) {
          var ct = Math.cos(beta) * Math.cos(phi - psi[k]);
          var Y = ct > -0.2 ? 0.55 + 0.437 * ct + 0.313 * ct * ct : 0.45;
          cz[k] = ct; dir[k] = GND * Math.max(ct, 0); dif[k] = GdH * Y + rho_g * GtH * 0.5;
        }
        cz[4] = sinb; dir[4] = GND * sinb; dif[4] = GdH;
        for (k = 0; k < 5; k++) tot[k] = dir[k] + dif[k];
      }
      out.tot.push(tot); out.dir.push(dir); out.dif.push(dif); out.cosz.push(cz); out.beta.push(beta / D2R); out.azi.push(azi);
    }
    return out;
  }

  // layers: [[L, k, rho, cp], ...] outside -> inside
  function grid(layers, P) {
    var C = [], Rhalf = [], links = [], Rpend = 0, Rext = 0;
    layers.forEach(function (ly) {
      var L = ly[0], k = ly[1], rho = ly[2], cp = ly[3];
      if (L <= 0) return;
      if (rho * cp * L < P.mass_min || !P.thermal_mass) { Rpend += L / k; return; }
      var nc = Math.max(1, Math.round(L / P.dx_max)), dx = L / nc;
      for (var c = 0; c < nc; c++) {
        if (C.length === 0) Rext = Rpend + dx / (2 * k);
        else links.push(Rhalf[Rhalf.length - 1] + Rpend + dx / (2 * k));
        Rpend = 0; C.push(rho * cp * dx); Rhalf.push(dx / (2 * k));
      }
    });
    var n = C.length, Rint = 0, Rtot;
    if (n === 0) Rtot = Rpend;
    else { Rint = Rhalf[n - 1] + Rpend; Rtot = Rext + links.reduce(function (a, b) { return a + b; }, 0) + Rint; }
    return { C: C, links: links, Rext: Rext, Rint: Rint, Rtot: Rtot, n: n };
  }

  function surfaceFlux(layers, P, wx, G, windward, alpha, vertical) {
    var Fg, Fs, dsky;
    if (vertical) { Fg = 0.5; Fs = 0.5; dsky = P.dsky * Math.cos(Math.PI / 4); }
    else { Fg = 0; Fs = 1; dsky = P.dsky; }
    var g = grid(layers, P), n = g.n, t_i = P.t_i;
    var hi_dn = vertical ? P.hi_wall : P.hi_ceil_down, hi_up = vertical ? P.hi_wall : P.hi_ceil_up;
    var q = new Array(24).fill(0), tes = new Array(24).fill(0);
    function coeffs(ts, to, v, ww) {
      var a = ww ? 2.38 : 2.86, b = ww ? 0.89 : 0.617;
      var hc = Math.sqrt(Math.pow(0.84 * Math.pow(Math.abs(ts - to), 1 / 3), 2) + Math.pow(a * Math.pow(v, b), 2));
      var Ts = ts + 273.15, Tg = to + 273.15, Tk = to - dsky + 273.15;
      return [hc, P.eps * SIG * Fg * (Ts * Ts + Tg * Tg) * (Ts + Tg), P.eps * SIG * Fs * (Ts * Ts + Tk * Tk) * (Ts + Tk)];
    }
    var h, cf, ts;
    if (n === 0) {
      for (h = 0; h < 24; h++) {
        var To = wx[h].T, hi = hi_dn, U = 0; ts = To;
        for (var it = 0; it < 50; it++) {
          cf = coeffs(ts, To, wx[h].V, windward[h]);
          U = 1 / (g.Rtot + 1 / hi);
          ts = (U * t_i + alpha * G[h] + cf[0] * To + cf[1] * To + cf[2] * (To - dsky)) / (U + cf[0] + cf[1] + cf[2]);
          hi = ts > t_i ? hi_dn : hi_up;
        }
        q[h] = U * (ts - t_i); tes[h] = ts;
      }
      return { q: q, tes: tes, R: g.Rtot };
    }
    var Kext = 1 / g.Rext, K = g.links.map(function (r) { return 1 / r; });
    var Kin_max = 1 / (g.Rint + 1 / Math.max(hi_dn, hi_up));
    var Kenv = Kext * 100 / (Kext + 100), dtc = Infinity;
    for (var i = 0; i < n; i++) {
      var left = i === 0 ? Kenv : K[i - 1], right = i === n - 1 ? Kin_max : K[i];
      dtc = Math.min(dtc, g.C[i] / (left + right));
    }
    var nsub = Math.max(Math.round(3600 / P.dt_max), Math.ceil(3600 / (0.8 * dtc))), dt = 3600 / nsub;
    var mean = 0; for (h = 0; h < 24; h++) mean += wx[h].T / 24;
    var T = new Array(n).fill(mean), fl = new Array(n + 1);
    ts = mean;
    for (var d = 1; d <= P.ndays; d++) {
      for (h = 0; h < 24; h++) {
        var qs = 0, tsum = 0, To2 = wx[h].T, V = wx[h].V, ww = windward[h], Gh = G[h];
        for (var s = 0; s < nsub; s++) {
          cf = coeffs(ts, To2, V, ww);
          ts = (Kext * T[0] + alpha * Gh + cf[0] * To2 + cf[1] * To2 + cf[2] * (To2 - dsky)) / (Kext + cf[0] + cf[1] + cf[2]);
          var hiv = T[n - 1] > t_i ? hi_dn : hi_up;
          var qin = (T[n - 1] - t_i) / (g.Rint + 1 / hiv);
          qs += qin; tsum += ts;
          fl[0] = Kext * (ts - T[0]);
          for (i = 1; i < n; i++) fl[i] = K[i - 1] * (T[i - 1] - T[i]);
          fl[n] = qin;
          for (i = 0; i < n; i++) T[i] += dt / g.C[i] * (fl[i] - fl[i + 1]);
        }
        if (d === P.ndays) { q[h] = qs / nsub; tes[h] = tsum / nsub; }
      }
    }
    return { q: q, tes: tes, R: g.Rtot };
  }

  var NAMES = ['Walls', 'Roof', 'Window conduction', 'Window solar', 'Infiltration (sensible)',
               'People (sensible)', 'Lights', 'Equipment', 'Infiltration (latent)', 'People (latent)'];
  var ISENS = [0, 1, 2, 3, 4, 5, 6, 7], ILAT = [8, 9];

  function schedule(name, P) {
    var blocks = name === 'Meeting' ? P.sched.meeting : name === 'Always' ? [[0, 24]] : P.sched.office;
    var s = [];
    for (var h = 1; h <= 24; h++) {
      var on = 0;
      blocks.forEach(function (b) { if (h > b[0] && h <= b[1]) on = 1; });
      s.push(on);
    }
    return s;
  }

  // rooms: {name, ns, ew, height, walls:{N,E,S,W} exposed lengths (building-relative faces),
  //         win (face), win_w, win_h, leak, people, q_sens, q_lat, equip_W, sch}
  function loads(P) {
    var S = P.site, wx = weather(S), rot = P.rotation || 0;
    var az = FACES.map(function (f) { return (BASE[f] + rot) % 360; });
    var sol = solar(S, az, P.rho_g);
    var Wo = wx.map(function (w) { return psych(w.T, w.RH, S.p_atm).W; });
    var Wi = psych(P.t_i, P.rh_i, S.p_atm).W;
    var vo = wx.map(function (w, h) { return RA * (w.T + 273.15) * (1 + 1.607858 * Wo[h]) / S.p_atm; });
    var cpm = Wo.map(function (W) { return CPA + CPV * W; });
    var flux = [], tes = [];
    for (var k = 0; k < 4; k++) {
      var Gk = sol.tot.map(function (r) { return r[k]; });
      var wwk = wx.map(function (w) { return angDiff(az[k], w.D) <= 90; });
      var fk = surfaceFlux(P.wall_layers, P, wx, Gk, wwk, P.alpha_wall, true);
      flux.push(fk.q); tes.push(fk.tes);
    }
    var fr = surfaceFlux(P.roof_layers, P, wx, sol.tot.map(function (r) { return r[4]; }), wx.map(function () { return true; }), P.alpha_roof, false);
    flux.push(fr.q); tes.push(fr.tes);
    var Rw = grid(P.wall_layers, P).Rtot, Rr = grid(P.roof_layers, P).Rtot;
    var Uwin = 1 / (1 / P.ho_win + 2 * P.glass_t / P.glass_k + P.R_gap + 1 / P.hi_wall);
    var U = [1 / (1 / 22.7 + Rw + 1 / P.hi_wall), 1 / (1 / 22.7 + Rr + 1 / P.hi_ceil_down), Uwin];

    var rooms = [], bld = { comp: [], cool: new Array(24).fill(0), sens: new Array(24).fill(0), lat: new Array(24).fill(0) };
    for (var h = 0; h < 24; h++) bld.comp.push(new Array(NAMES.length).fill(0));
    var area_tot = 0;
    P.rooms.forEach(function (r) {
      var kw = FACES.indexOf(r.win), area = r.ns * r.ew, Awin = r.win_w * r.win_h;
      area_tot += area;
      var Aw = FACES.map(function (f) { return (r.walls[f] || 0) * r.height; });
      Aw[kw] = Math.max(Aw[kw] - Awin, 0);
      var so = schedule(r.sch, P), sl = schedule('Office', P);
      var z = { name: r.name, area: area, comp: [], sens: [], lat: [], cool: [] };
      for (var h = 0; h < 24; h++) {
        var c = new Array(NAMES.length).fill(0), w = wx[h];
        c[0] = flux[0][h] * Aw[0] + flux[1][h] * Aw[1] + flux[2][h] * Aw[2] + flux[3][h] * Aw[3];
        c[1] = area * flux[4][h];
        c[2] = Uwin * Awin * (w.T - P.t_i);
        var theta = Math.min(Math.acos(Math.min(1, Math.max(-1, sol.cosz[h][kw]))) / D2R, 90);
        var shgc = interp(P.shgc_ang, P.shgc, theta);
        c[3] = Awin * P.iac * shgc * sol.dir[h][kw] + Awin * P.iac * P.shgc_d * sol.dif[h][kw];
        var ang = angDiff(az[kw], w.D);
        var cpw = ang < 45 ? P.cp_windward : ang > 135 ? P.cp_leeward : P.cp_side;
        var Q = P.Cd * r.leak * w.V * Math.sqrt(Math.max(cpw, 0)), m = Q / vo[h];
        c[4] = m * cpm[h] * (w.T - P.t_i);
        c[8] = m * (Wo[h] - Wi) * HFG;
        c[5] = r.people * r.q_sens * so[h];
        c[9] = r.people * r.q_lat * so[h];
        c[6] = P.lpd * area * P.F_ballast * P.F_use * sl[h];
        c[7] = r.equip_W * so[h];
        var sens = 0, lat = 0;
        ISENS.forEach(function (i) { sens += c[i]; });
        ILAT.forEach(function (i) { lat += c[i]; });
        z.comp.push(c); z.sens.push(sens); z.lat.push(lat);
        z.cool.push(Math.max(sens, 0) + Math.max(lat, 0));
        for (var i = 0; i < c.length; i++) bld.comp[h][i] += c[i];
        bld.sens[h] += sens; bld.lat[h] += lat; bld.cool[h] += z.cool[h];
      }
      var pk = 0, ph = 0;
      z.cool.forEach(function (v, i) { if (v > pk) { pk = v; ph = i; } });
      z.peak = pk; z.peakHour = ph + 1;
      rooms.push(z);
    });
    var bp = 0, bh = 0;
    bld.cool.forEach(function (v, i) { if (v > bp) { bp = v; bh = i; } });
    bld.peak = bp; bld.peakHour = bh + 1; bld.area = area_tot;
    bld.peakSens = Math.max(bld.sens[bh], 0); bld.peakLat = Math.max(bld.lat[bh], 0);
    bld.energy = bld.cool.reduce(function (a, b) { return a + b; }, 0) / 1000;
    return { names: NAMES, wx: wx, solar: sol, flux: flux, tes: tes, U: U, rooms: rooms, bld: bld,
             sumRoomPeaks: rooms.reduce(function (a, z) { return a + z.peak; }, 0), azimuths: az };
  }

  function heating(P) {
    var S = P.site, h = S.heat, rot = P.rotation || 0;
    var t_i = P.heat_t_i, dT = t_i - h.t_o;
    var sumR = function (ls) { return ls.reduce(function (a, l) { return a + (l[0] > 0 ? l[0] / l[1] : 0); }, 0); };
    var Uw = 1 / (1 / P.heat_ho + sumR(P.wall_layers) + 1 / P.hi_wall);
    var Ur = 1 / (1 / P.heat_ho + sumR(P.roof_layers) + 1 / P.heat_hi_ceil);
    var Ug = 1 / (1 / P.heat_ho + 2 * P.glass_t / P.glass_k + P.R_gap + 1 / P.hi_wall);
    var Wo = psych(h.t_o, h.rh_o, S.p_atm).W, Wi = psych(t_i, P.heat_rh_i, S.p_atm).W;
    var vo = RA * (h.t_o + 273.15) * (1 + 1.607858 * Wo) / S.p_atm, cpm = CPA + CPV * Wo;
    var names = ['Walls', 'Roof', 'Windows', 'Slab edge', 'Infiltration (sensible)', 'Infiltration (latent)'];
    var out = { names: names, rooms: [], total: 0, U: [Uw, Ur, Ug], dT: dT };
    P.rooms.forEach(function (r) {
      var kw = FACES.indexOf(r.win), area = r.ns * r.ew, Awin = r.win_w * r.win_h;
      var per = FACES.reduce(function (a, f) { return a + (r.walls[f] || 0); }, 0);
      var Aw = Math.max(per * r.height - Awin, 0);
      var ang = angDiff((BASE[r.win] + rot) % 360, h.wind_dir);
      var cpw = ang < 45 ? P.cp_windward : ang > 135 ? P.cp_leeward : P.cp_side;
      var Q = P.Cd * r.leak * h.wind * Math.sqrt(Math.max(cpw, 0));
      var q = [Uw * Aw * dT, Ur * area * dT, Ug * Awin * dT, P.heat_Fp * per * dT,
               Q / vo * cpm * dT, Math.max(Q / vo * (Wi - Wo) * HFG, 0)];
      var tot = q.reduce(function (a, b) { return a + b; }, 0);
      out.rooms.push({ name: r.name, q: q, total: Math.max(tot, 0) });
      out.total += Math.max(tot, 0);
    });
    return out;
  }

  function defaults() {
    return {
      rotation: 0, rho_g: 0.2, t_i: 24, rh_i: 50,
      heat_t_i: 22, heat_rh_i: 30, heat_ho: 34.0, heat_hi_ceil: 9.26, heat_Fp: 1.2,
      wall_layers: [[0.020, 0.72, 1860, 840], [0.000, 0.040, 16, 1210], [0.200, 0.72, 1920, 835], [0.015, 0.22, 1680, 1085]],
      roof_layers: [[0.150, 1.40, 2300, 880], [0.050, 0.040, 16, 1210], [0.015, 0.17, 800, 1090]],
      alpha_wall: 0.6, alpha_roof: 0.6, eps: 0.9, hi_wall: 8.29, hi_ceil_down: 6.13, hi_ceil_up: 9.26, dsky: 6.0,
      glass_t: 0.006, glass_k: 1.4, R_gap: 0.16, ho_win: 22.7,
      shgc_ang: [0, 40, 50, 60, 70, 80, 90], shgc: [0.70, 0.67, 0.64, 0.58, 0.45, 0.23, 0.00], shgc_d: 0.60, iac: 1.0,
      Cd: 0.6, cp_windward: 0.6, cp_side: 0.1, cp_leeward: -0.3,
      lpd: 15, F_ballast: 1.25, F_use: 0.9, sched: { office: [[8, 17]], meeting: [[9, 12], [13, 16]] },
      dt_max: 300, ndays: 4, dx_max: 0.05, mass_min: 5000, thermal_mass: true
    };
  }

  var API = { psych: psych, siteFromEWD: siteFromEWD, weather: weather, solar: solar, loads: loads,
              heating: heating, defaults: defaults, NAMES: NAMES, X81: X81 };
  if (typeof module !== 'undefined' && module.exports) module.exports = API;
  else root.HVAC = API;
})(this);
