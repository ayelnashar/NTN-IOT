"""Simulation engine: one (stack, scenario) case -> KPI dictionary (v1.5).

Per Monte Carlo sample
  1. a message is generated at a random time in the arrival window (12-36 h of
     a 48 h orbit run, so earlier backlog and later contacts both exist); the
     device waits for the next contact and, by policy, for a minimum elevation;
  2. executed per-device schedules (Case.device_schedule, P01/P02): every
     device generates messages at its own phase; one persistent FIFO and
     next-free time per device carry across contacts (LoRa family: each
     message occupies the device for its copies and duty-cycle off-time);
     a transmission starts only at a policy-allowed step, inside a dwell of
     the cell's fixed beam calendar, and only if it fits in the contact,
     looping over opportunities until it fits or expires. A stratified grid
     of device schedules is computed once per configuration; the release
     profile (background traffic) and the Monte Carlo targets are drawn
     from the SAME executed schedules;
  3. path loss, allowances, satellite gain; noise plus aggregate interference;
  4. traffic seen by the cell at that time step comes from the event-driven
     release profile: every generation instant is mapped through the same
     transmit policy, expired messages are discarded, and the resulting
     transmissions are counted per time step (F08);
  5. access and link: LoRa ALOHA with capture; LR-FHSS packet-level hopping
     grids; NB-IoT NPUSCH from TS 36.213 TBS/RU/repetition tables with link
     adaptation, fading looks from airtime and HARQ (F07); RACH per CE level;
     scheduled capacity with admission control; symmetric frequency-offset and
     drift limits for all technologies (F15);
  6. latency and energy from one timeline; the transaction must fit inside the
     remaining contact; deadline check.

Reported delivery (pdr, pdr_deadline) is UPLINK RECEPTION at the satellite
(transparent payload: at the gateway). From v1.6 the downlink is modelled
(downlink.py): for 3GPP stacks the random-access response, every uplink grant
and the final acknowledgement/release are downlink messages with their own
link budget, repetitions, fading, re-sends and cell downlink load, so they
gate uplink delivery itself; pdr_confirmed_deadline also requires the final
acknowledgement. For LoRaWAN stacks the reported uplink delivery is the
unconfirmed mode; the confirmed mode adds an acknowledgement in RX1 or RX2
served by one satellite transmitter without queueing (a stationary on-off
calendar with per-window duty budgets) and, for half-duplex ISM gateways, the
loss of uplink packets that overlap the gateway's own transmissions. Ground-segment availability is not modelled
(ground_delay_s can add a store-and-forward wait).
"""
import hashlib
import json
import math
import os

from . import geometry as G
from . import channel as CH
from . import phy as P
from . import access as A
from . import energy as E
from . import interference as I
from . import nbiot as NB
from . import downlink as DL
from . import txn as TX
from . import retx as RT
from .antenna import airy_rel_db
from .antenna import SatAntenna
from .rng import Rng
from . import presets as PR

MODEL_VERSION = "2.2.0"
_TL_CACHE = {}
_PROF_CACHE = {}


def _merge(base, over):
    d = dict(base)
    if over:
        d.update(over)
    return d


def wilson(k, n, z=1.96):
    """95 % Wilson score interval for a binomial proportion."""
    if n == 0:
        return (None, None)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def timeline(const_key, g, cache_dir=None, const_over=None):
    c = _merge(PR.CONSTELLATIONS[const_key], const_over)
    ident = json.dumps(dict(c=c, site=g["site"], mask=g["elev_mask_deg"], t=g["t_end_s"],
                            dt=g["dt_s"], serving=g.get("serving", "sticky"), v="tl-1"), sort_keys=True)
    key = const_key + "_" + hashlib.sha1(ident.encode()).hexdigest()[:12]
    if key in _TL_CACHE:
        return _TL_CACHE[key]
    path = os.path.join(cache_dir, key + ".json") if cache_dir else None
    if path and os.path.exists(path):
        with open(path) as f:
            tl = json.load(f)
    else:
        sats = G.walker(c["n"], c["planes"], c["inc"], c["h"], c.get("phasing", 1))
        tl = G.visibility_timeline(sats, g["site"]["lat"], g["site"]["lon"], g["t_end_s"],
                                   g["dt_s"], g["elev_mask_deg"], g.get("serving", "sticky"))
        if path:
            os.makedirs(cache_dir, exist_ok=True)
            with open(path, "w") as f:
                json.dump(tl, f)
    _TL_CACHE[key] = tl
    return tl


class Case:
    """Resolved configuration and cached link quantities for one case."""

    def __init__(self, stack, scen, stack_over=None, scen_over=None, g_over=None, cache_dir=None):
        self.st = _merge(PR.STACKS[stack], stack_over)
        self.sc = _merge(PR.SCENARIOS[scen], scen_over)
        self.g = _merge(PR.GLOBAL, g_over)
        self.amode = self.g.get("angle_mode", "interp")           # case-local propagation setting (N10)
        self.stack_key, self.scen_key = stack, scen
        self.const = PR.CONSTELLATIONS[self.st["const"]]
        self.h = self.const["h"]
        self.f = self.st["f_hz"]
        sat_cfg = dict(PR.SATELLITES[self.st["sat"]])
        sat_cfg.setdefault("sidelobe_model", self.g.get("sidelobe_model", "airy"))
        if "beams_per_sat" in self.st:
            sat_cfg["beams_per_sat"] = self.st["beams_per_sat"]
        self.ant = SatAntenna(sat_cfg, self.f)
        self.mask = self.g["elev_mask_deg"]
        if self.ant.kind == "broad":          # served region limited by the nadir beam
            a = math.radians(self.ant.bw / 2)
            c = (G.RE_KM + self.h) * math.sin(a) / G.RE_KM
            if c < 1:
                self.mask = max(self.mask, math.degrees(math.acos(c)))
        self.g = dict(self.g, elev_mask_deg=round(self.mask, 1))
        self.tl = timeline(self.st["const"], self.g, cache_dir)
        self.a0 = int(self.g["arrival_start_s"] / self.tl["dt"])
        self.n_arr = int(self.g["arrival_window_s"] / self.tl["dt"])
        self.cov = G.coverage_stats(self.tl, self.g["arrival_window_s"], self.g["arrival_start_s"])
        self.tech = self.st["tech"]
        self.eirp_dev = self.st["ptx_dbm"] + self.st["g_dev_dbi"] - self.sc["device_loss_db"]
        self.allow = self.g["pol_loss_db"] + self.g["scint_margin_db"] + self.g["gas_loss_db"]
        self.eirp = self.eirp_dev - self.allow
        self.n0 = P.K_DBM + 10 * math.log10(self.ant.t_sys_k())
        self._i0, self._pool, self._prof = {}, {}, None
        self.payload_phy = self.sc["payload_b"] + P.LORAWAN_OVERHEAD_B
        if self.tech == "LORA":
            self.toa = P.lora_toa_s(self.st["sf"], self.payload_phy)
            self.snr_req = P.LORA_SNR_DB[self.st["sf"]]
            self.rx_bw = 125e3
        elif self.tech == "LRFHSS":
            self.frame = P.lrfhss_frame(self.st["dr"], self.payload_phy)
            self.toa = self.frame["toa_s"]
            self.snr_req = self.frame["snr_req_db"]
            self.rx_bw = P.LRFHSS_OBW_HZ
        else:
            self.bits = (self.sc["payload_b"] + P.CELLULAR[self.tech]["overhead_b"]) * 8
            self.rach = self.st.get("rach") or PR.RACH[self.tech]
            for lvl in self.rach["ce"]:
                if lvl["period_s"] < lvl["reps"] * self.rach["preamble_s"]:
                    raise ValueError(f"RACH period {lvl['period_s']} s shorter than {lvl['reps']} x preamble")
            self.front = None
            if self.tech == "NBIOT" and self.g["nbiot_model"] == "tables":
                self.front = NB.frontier(self.bits, calibration=self.g["nbiot_calibration"],
                                         objective=self.g.get("nbiot_objective", "resource"))
                if not self.front:
                    raise ValueError("no NB-IoT configuration can carry this message")
        # device busy time per message (LoRa family): drives the per-device FIFO backlog (M04)
        self.per_msg = 0.0
        if self.tech in ("LORA", "LRFHSS"):
            copies, dcl = self.st.get("copies", 1), self.st.get("duty_cycle_limit")
            gap = self.toa * (1 / dcl - 1) if dcl else self.toa
            self.gap = gap
            self.per_msg = copies * self.toa + (copies - 1) * gap + (gap if dcl else 0.0)
        self._pidx = None
        self._nxt_allowed = None
        self._grid = None
        self.feeder_km = G.slant_range_km(self.h, self.g["feeder_el_deg"]) if self.st.get("payload") == "transparent" else 0.0
        # finite active beams (F10): beam-hopping duty when cells outnumber beams
        self.beam_duty = 1.0
        nb = self.ant.cfg.get("beams_per_sat")
        if self.ant.kind == "multibeam" and nb:
            svc = G.footprint_area_km2(self.h, self.g["elev_mask_deg"])
            cells = svc / self.cell_area(45.0)
            self.beam_duty = min(1.0, nb / cells)
        # ---------------------------------------------------------- downlink (v1.6)
        self.dl_on = bool(self.g.get("downlink", True))
        sat = PR.SATELLITES[self.st["sat"]]
        self.f_dl = self.st.get("f_dl_hz", self.f)
        self.dl_bw = DL.TECH[self.tech]["bw_hz"] if self.tech in DL.TECH else 125e3
        if "dl_rf_psd_dbw_mhz" in sat:               # array: aperture gain at the downlink frequency
            g_dl = SatAntenna(dict(sat_cfg), self.f_dl).g0
            dens = sat["dl_rf_psd_dbw_mhz"] + g_dl
        else:
            dens = sat["dl_eirp_dbw_mhz"]
        dens += self.g.get("dl_eirp_offset_db", 0.0)
        self.dl_eirp_dbw_mhz = dens
        eirp = dens + 10 * math.log10(self.dl_bw / 1e6) + 30.0
        if self.st.get("dl_eirp_cap_dbm") is not None:
            eirp = min(eirp, self.st["dl_eirp_cap_dbm"])
        self.dl_eirp_dbm = eirp
        nf = self.g["dl_nf_cell_db"] if self.tech in DL.TECH else self.g["dl_nf_lora_db"]
        self.dl_n_dbm = -174.0 + nf + 10 * math.log10(self.dl_bw)
        self.dl_duty = self.st.get("dl_duty")
        self.half_duplex = bool(self.st.get("gw_half_duplex", False))   # ISM: RX2 only (RX1 at 25 mW, 1 %)
        self.dl_beta = NB.CALIBRATION[self.g["nbiot_calibration"]]
        # downlink multibeam pattern: same aperture and beam layout, beamwidth at f_dl (v1.7, D11)
        self.dl_bw_deg = self.ant.bw * self.f / self.f_dl if self.ant.kind == "multibeam" else None
        if self.tech in DL.TECH:
            self.dl_floor = self.g.get("dl_floor_db", DL.SNR_FLOOR_DB)
            self.rar_cfg = DL.rar_level_configs(self.tech, self.dl_beta, self.g["la_margin_db"], self.dl_floor)
            self.rar_tab = DL.rar_pdu_table(self.tech, self.dl_beta, self.g["la_margin_db"], self.dl_floor)
            # v1.11: legal response windows and contention-resolution timers per coverage level.
            # NB-IoT: window = pp x NPDCCH period, period = Rmax x G (TS 36.331 RACH-Info-NB, NPDCCH-ConfigCommon);
            # Rmax is the smallest power of 2 that carries the response control at the level's SNR threshold.
            # LTE-M: ra-ResponseWindowSize-r13 in subframes. The window opens one UE-satellite-gNB round trip
            # after the preamble (TS 36.321 V17 5.1.4), which the transaction applies.
            av_ = DL.TECH[self.tech]["avail"]
            if self.tech == "NBIOT":
                rmax = [2 ** math.ceil(math.log2(max(1, self.rar_tab[l][1]["ctrl"]["r"]))) for l in range(3)]
                per_ = [r * self.g["npdcch_g_ra"] * 1e-3 for r in rmax]
                self.ra_rmax = rmax
                # v2.2: both capped at 10.24 s (TS 36.331 RACH-ConfigCommon-NB field descriptions, FDD)
                self.ra_win = [min(self.g["ra_window_pp"] * x, 10.24) for x in per_]
                self.cr_timer = [min(self.g["cr_timer_pp"] * x, 10.24) for x in per_]
            else:
                self.ra_rmax = [None] * 3
                self.ra_win = [self.g["ltem_ra_window_s"]] * 3
                self.cr_timer = [self.g["ltem_cr_timer_s"]] * 3
            self.ra_ctrl_s = [self.rar_tab[l][1]["ctrl"]["sf"] * 1e-3 / av_ if "sf" in self.rar_tab[l][1]["ctrl"]
                              else self.rar_tab[l][1]["ctrl"]["r"] * 1e-3 / av_ for l in range(3)]
            # satellite-wide downlink RF power: one carrier in every beam of the footprint (D11)
            if "dl_rf_psd_dbw_mhz" in sat and self.ant.kind == "multibeam":
                n_beams = G.footprint_area_km2(self.h, self.g["elev_mask_deg"]) / self.cell_area(45.0)
                p_beam_w = 10 ** ((sat["dl_rf_psd_dbw_mhz"] + 10 * math.log10(self.dl_bw / 1e6)) / 10)
                self.dl_rf_budget = dict(beams=n_beams, w_per_beam=p_beam_w, w_total=n_beams * p_beam_w)
        if self.tech in ("LORA", "LRFHSS"):
            snr_edge = self.dl_snr_median(max(self.mask, 10.0))
            self.sf_dl = self.st.get("dl_sf") or next((sf for sf in range(7, 13)
                                                       if snr_edge >= P.LORA_SNR_DB[sf] + self.g["dl_sf_margin_db"]), 12)
            self.t_ack = P.lora_toa_s(self.sf_dl, DL.ACK_PHY_B, crc=False)
            # receive windows (v1.7, D06): RX1 uses the regional-parameter data-rate mapping
            # (RX1DROffset 0) on the uplink channel in the ISM band; RX2 the configured rate
            ism = self.st.get("spectrum") == "ism"
            # RX1 rate: EU868 regional mapping in the ISM band (DR8 -> DR1); licensed bands have no
            # regional-parameter set, so RX1 uses the configured downlink rate unless 'eu868' is forced
            eu = ism or self.g.get("rx1_mapping", "configured") == "eu868"
            sf1 = (self.st.get("sf", 12) if self.tech == "LORA" else DL.RX1_SF_LRFHSS) if eu else self.sf_dl
            f1 = self.f if ism else self.f_dl
            e1 = min(self.dl_eirp_dbm, DL.ISM_RX1_EIRP_DBM) if ism else self.dl_eirp_dbm
            snr1 = self.dl_snr_median(max(self.mask, 10.0), eirp_dbm=e1, f_dl=f1)
            t1 = P.lora_toa_s(sf1, DL.ACK_PHY_B, crc=False)
            use1 = ((self.st.get("ack_windows") or 2) > 1 and snr1 >= P.LORA_SNR_DB[sf1] + self.g["dl_sf_margin_db"])
            if use1 and self.g.get("ack_policy", "fastest") == "fastest" and self.t_ack < t1:
                use1 = False        # airtime-aware network server: RX2 is faster, so RX1 is not used
            self.ack_win = [dict(used=use1, sf=sf1, f=f1, eirp=e1, delay=DL.RX1_DELAY_S,
                                 duty=DL.ISM_RX1_DUTY if ism else None,
                                 t=t1, snr_edge=snr1),
                            dict(used=True, sf=self.sf_dl, f=self.f_dl, eirp=self.dl_eirp_dbm, delay=DL.RX2_DELAY_S,
                                 duty=self.dl_duty, t=self.t_ack, snr_edge=snr_edge)]

    # ------------------------------------------------------------ interference
    def i0(self, el):
        b = int(round(max(10, min(90, el)) / 10.0) * 10)
        if b in self._i0:
            return self._i0[b]
        tot = 0.0
        pol = self.g["pol_loss_db"]
        if self.st.get("spectrum") == "ism":
            dens = PR.ISM_ACTIVITY[self.st.get("ism", "low")]
            v = I.aggregate_i0_dbm_hz(self.ant, self.h, self.f, dens, self.g["ism_eirp_dbm"],
                                      self.g["ism_band_hz"], "suburban", extra_loss_db=pol, serving_el_deg=b,
                                      angle_mode=self.amode)
            tot += 10 ** (v / 10) if v > -900 else 0.0
        if self.st.get("coexistence") == "cochannel" and not self.sc["tn_down"]:
            loss = I.indoor_mix_loss_db(self.g["tn_indoor_frac"], self.g["tn_bpl_db"]) + pol
            v = I.aggregate_i0_dbm_hz(self.ant, self.h, self.f, self.sc["tn_active_km2"],
                                      self.g["tn_ue_eirp_dbm"], self.g["tn_carrier_hz"],
                                      self.sc["env"], extra_loss_db=loss, serving_el_deg=b, angle_mode=self.amode)
            tot += 10 ** (v / 10) if v > -900 else 0.0
        val = 10 * math.log10(tot) if tot > 0 else -999.0
        self._i0[b] = val
        return val

    def n0_eff(self, el):
        return I.effective_n0(self.n0, self.i0(el))

    # ------------------------------------------------------------ population and traffic
    def cell_area(self, el):
        if self.ant.kind == "multibeam":
            return self.ant.beam_spot_area_km2(self.h, el, G.slant_range_km(self.h, el))
        return G.footprint_area_km2(self.h, self.g["elev_mask_deg"])

    def devices_in_cell(self, el):
        sc = self.sc
        a = self.cell_area(el)
        n = sc["local_density_km2"] * min(sc["local_area_km2"], a) + sc["background_density_km2"] * a
        return sc.get("load_scale", 1.0) * n, a

    def policy_index(self, i):
        """Deterministic transmit step for a message generated at step i, or None."""
        tl = self.tl
        j = tl["next_vis"][i] if i < len(tl["next_vis"]) else None
        if j is None:
            return None
        pol = self.st.get("tx_policy", self.g["tx_policy"])
        if pol == "elev_threshold":
            end = tl["pass_end"][j]
            k = j
            while k <= end and tl["el"][k] < self.g["tx_min_elev_deg"]:
                k += 1
            if k <= end:
                return k
            pol = "best_in_pass"
        if pol == "best_in_pass":
            end = tl["pass_end"][j]
            best = j
            for k in range(j, end + 1):
                if tl["el"][k] > tl["el"][best]:
                    best = k
            return best
        return j

    def pidx(self, i):
        if self._pidx is None:
            self._pidx = [self.policy_index(k) for k in range(len(self.tl["t"]))]
        return self._pidx[i] if 0 <= i < len(self._pidx) else None

    def jitter_span(self, jb):
        end = self.tl["pass_end"][jb]
        return max(1, min(int(round(self.g["release_jitter_s"] / self.tl["dt"])), end - jb + 1))

    def _allowed(self):
        """next_allowed[s]: first step >= s at which the transmit policy lets a
        message start (pidx(s) == s), or None."""
        if self._nxt_allowed is None:
            n = len(self.tl["t"])
            nxt = [None] * (n + 1)
            for k in range(n - 1, -1, -1):
                nxt[k] = k if self.pidx(k) == k else nxt[k + 1]
            self._nxt_allowed = nxt
        return self._nxt_allowed

    def next_start(self, t, need, u_jit, u_hop):
        """Earliest start >= t that is policy-allowed, inside a dwell of the
        cell's beam calendar (period hop_frame/duty, dwell hop_frame, cell
        offset u_hop) and leaves `need` seconds before the contact ends.
        Opening a new allowed window applies the device's release slot
        (u_jit x jitter span). Loops over opportunities (P02)."""
        tl, dt = self.tl, self.tl["dt"]
        n = len(tl["t"])
        nxt = self._allowed()
        duty = self.beam_duty
        per = self.g["hop_frame_s"] / duty if duty < 1.0 else None
        s_ = int(t // dt)
        while 0 <= s_ < n:
            sa = nxt[s_]
            if sa is None:
                return None
            t_c = t if (sa == s_ and t >= sa * dt) else sa * dt + u_jit * self.jitter_span(sa) * dt
            if per is not None:                                   # fixed beam calendar for this cell
                ph = (t_c - u_hop * per) % per
                if ph >= self.g["hop_frame_s"]:
                    t_c += per - ph
            sc = int(t_c // dt)
            if sc >= n:
                return None
            if not tl["vis"][sc] or nxt[sc] != sc:
                s_ = max(sc, s_ + 1); t = s_ * dt; continue
            end = tl["pass_end"][sc]
            if t_c + need <= (end + 1) * dt:
                return t_c
            s_ = end + 1; t = s_ * dt
        return None

    def device_schedule(self, phase, u_jit, u_hop):
        """Executed schedule of one device over the horizon (P01): messages at
        phase + k*interval, served first-in first-out with a persistent
        next-free time; expired messages are dropped without airtime.
        Returns a list of (generation time, status, start time)."""
        T, dl, disc = self.sc["interval_s"], self.sc["deadline_s"], self.g["discard_expired"]
        t_end = len(self.tl["t"]) * self.tl["dt"]
        if self.tech in ("LORA", "LRFHSS"):
            need = self.toa            # pass prediction from ephemeris: the packet must fit
        else:                          # Rel-17 NTN cell stop time (t-Service): sync + GNSS fix must fit
            need = E.DEVICES[self.st["device"]]["sync_s"] + _gnss_s(self, self.st["device"])
        recs, t_free, gt = [], -1e30, phase
        while gt < t_end:
            st0 = self.next_start(max(gt, t_free), need, u_jit, u_hop)
            if st0 is None:
                recs.append((gt, "lost", None))
            elif disc and st0 - gt > dl:
                recs.append((gt, "expired", st0))
            else:
                recs.append((gt, "ok", st0))
                if self.per_msg > 0:
                    t_free = st0 + self.per_msg
            gt += T
        return recs

    def schedule_grid(self, n_phase=None, n_jit=6, n_hop=4):
        """Stratified grid of device schedules (phase x release slot x beam
        phase), independent of load and seed and cached per configuration."""
        if self._grid is not None and n_phase is None:
            return self._grid
        dt, T = self.tl["dt"], self.sc["interval_s"]
        np_ = n_phase or max(16, int(round(2 * T / dt)))
        nh = n_hop if self.beam_duty < 1.0 else 1
        gkey = json.dumps([self.st, {k: v for k, v in self.sc.items() if k != "load_scale"},
                           {k: v for k, v in self.g.items() if k not in ("seed", "n_mc")}, self.beam_duty,
                           self.per_msg, self.toa if self.tech in ("LORA", "LRFHSS") else 0.0,
                           len(self.tl["t"]), np_, n_jit, nh], sort_keys=True, default=str)
        if gkey not in _PROF_CACHE:
            grid = [self.device_schedule((i + 0.5) / np_ * T, (q + 0.5) / n_jit, (h + 0.5) / nh)
                    for i in range(np_) for q in range(n_jit) for h in range(nh)]
            _PROF_CACHE[gkey] = grid
        if n_phase is None:
            self._grid = _PROF_CACHE[gkey]
        return _PROF_CACHE[gkey]

    def profile(self, grid=None):
        """Release profile from the executed schedules: m[j] = number of
        generation steps' worth of messages starting at step j, i.e.
        (interval/dt) x starts per device in step j (F08, P01)."""
        if self._prof is not None and grid is None:
            return self._prof
        grid = grid or self.schedule_grid()
        n, dt, T = len(self.tl["t"]), self.tl["dt"], self.sc["interval_s"]
        m = [0.0] * n
        w = (T / dt) / len(grid)
        cnt = {"ok": 0, "expired": 0, "lost": 0}
        for recs in grid:
            for gt, stt, st0 in recs:
                cnt[stt] += 1
                if stt == "ok":
                    m[int(st0 // dt)] += w
        tot = max(1, sum(cnt.values()))
        vis = sum(1 for v in self.tl["vis"] if v)
        prof = dict(m=m, expired_frac=cnt["expired"] / tot, lost_frac=cnt["lost"] / tot,
                    m_bar=n * cnt["ok"] / tot / max(vis, 1))
        if grid is self._grid:
            self._prof = prof
        return prof

    def msg_rate(self, el, j=None):
        """Packets/s offered to one cell at transmit step j (event model) or
        averaged over contacts (fluid model / broad footprints)."""
        n, _ = self.devices_in_cell(el)
        base = n / self.sc["interval_s"]
        if self.g["traffic_model"] == "event":
            pr = self.profile()
            if self.ant.kind == "multibeam" and j is not None:
                mj = pr["m"][j]                         # exact release count, no smoothing (N02)
            else:                                        # broad footprint: devices' contacts are smeared
                mj = pr["m_bar"]
            lam = base * mj
        else:
            lam = base / max(self.cov["coverage_fraction"], 1e-6)
        lam /= self.beam_duty
        lam *= 1.0 + self.st.get("other_networks_load", 0.0)
        return lam * self.st.get("copies", 1)

    # ------------------------------------------------------------ received power
    def rx_power_dbm(self, el, rng, offset=None, fading=False):
        d = G.slant_range_km(self.h, el)
        los, extra = CH.sample_loss_db(self.sc["env"], max(el, 10.0), rng, self.amode)
        a = G.off_nadir_deg(self.h, el)
        if offset is None:
            offset = math.sqrt(rng.random()) if self.ant.kind == "multibeam" else 0.0
        g = self.ant.gain_toward(a, offset)
        p = self.eirp - CH.fspl_db(d, self.f) - extra + g
        if fading:
            k = self.g["fade_k_los_db"] if los else self.g["fade_k_nlos_db"]
            p += 10 * math.log10(max(rng.rician_power(k), 1e-12))
        return p, los, offset

    # ------------------------------------------------------------ downlink (v1.6)
    def _dl_from_rel(self, el, rel_db, eirp_dbm=None, f_dl=None):
        """Downlink SNR (no fast fading, no inter-beam interference) for a device
        whose satellite-gain-minus-excess-loss is rel_db relative to peak."""
        d = G.slant_range_km(self.h, el)
        eirp = self.dl_eirp_dbm if eirp_dbm is None else eirp_dbm
        f = self.f_dl if f_dl is None else f_dl
        rx = (eirp + rel_db - CH.fspl_db(d, f) - self.allow
              - self.sc["device_loss_db"] + self.st["g_dev_dbi"])
        return rx - self.dl_n_dbm

    def _dl_pattern_shift(self, off):
        """Downlink minus uplink in-beam relative gain at the same physical
        direction (multibeam: parabolic main lobe, beamwidth scaled by f/f_dl)."""
        if self.ant.kind != "multibeam":
            return 0.0
        r = self.ant.bw / self.dl_bw_deg
        return -3.0 * (off * r) ** 2 + 3.0 * off ** 2

    def dl_snr_lt(self, s, phi, eirp_dbm=None, f_dl=None):
        """Long-term downlink SINR of a Monte Carlo device: the uplink realisation
        (direction, clutter, shadowing) re-evaluated at the downlink frequency,
        EIRP and beamwidth, plus co-channel beams for multibeam satellites."""
        d = G.slant_range_km(self.h, s["el"])
        rel = s["p"] - self.eirp + CH.fspl_db(d, self.f) - self.ant.g0 + self._dl_pattern_shift(s.get("off", 0.0))
        snr = self._dl_from_rel(s["el"], rel, eirp_dbm, f_dl)
        if self.ant.kind == "multibeam":
            ci = DL.c_over_i_db(s.get("off", 0.0), phi, airy_rel_db, self.ant.bw, self.g["dl_reuse"], self.dl_bw_deg)
            snr = -10 * math.log10(10 ** (-snr / 10) + 10 ** (-ci / 10))
        return snr

    def dl_snr_median(self, el, los=True, eirp_dbm=None, f_dl=None):
        extra = CH.median_loss_db(self.sc["env"], max(el, 10.0), los, self.amode)
        rel = self.ant.gain_toward(G.off_nadir_deg(self.h, el), 0.0) - self.ant.g0 - extra
        snr = self._dl_from_rel(el, rel, eirp_dbm, f_dl)
        if self.ant.kind == "multibeam":
            ci = DL.c_over_i_db(0.0, 0.0, airy_rel_db, self.ant.bw, self.g["dl_reuse"], self.dl_bw_deg)
            snr = -10 * math.log10(10 ** (-snr / 10) + 10 ** (-ci / 10))
        return snr

    def pool(self, el):
        b = int(round(max(10, min(90, el)) / 10.0) * 10) if self.ant.kind == "multibeam" else 0
        if b in self._pool:
            return self._pool[b]
        rng = Rng(self.g["seed"] + 7 + b)
        out = []
        psi_max = G.central_angle_rad(self.h, self.g["elev_mask_deg"])
        for _ in range(self.g["pool_size"]):
            if self.ant.kind == "multibeam":
                e = b
            else:
                cpsi = 1 - rng.random() * (1 - math.cos(psi_max))
                e = G.elev_from_central_angle_deg(self.h, math.acos(cpsi))
            p = self.rx_power_dbm(max(e, self.g["elev_mask_deg"]), rng, fading=True)[0]
            out.append(10 ** (p / 10))
        out = A.Pool(out)
        self._pool[b] = out
        return out

    # ------------------------------------------------------------ deterministic margin
    def required_cn0(self):
        if self.tech == "LORA":
            return self.snr_req + 10 * math.log10(125e3)
        if self.tech == "LRFHSS":
            return self.snr_req + 10 * math.log10(P.LRFHSS_OBW_HZ)
        if self.front:
            return self.front[0]["cn0_req_dbhz"]
        c = P.CELLULAR[self.tech]
        return c["ebn0_db"] + 10 * math.log10(c["floor_bps"])

    def margin_at(self, el, los=True):
        d = G.slant_range_km(self.h, el)
        extra = CH.median_loss_db(self.sc["env"], max(el, 10.0), los, self.amode)
        g = self.ant.gain_toward(G.off_nadir_deg(self.h, el), 0.0)
        p = self.eirp - CH.fspl_db(d, self.f) - extra + g
        cn0 = p - self.n0_eff(el)
        out = dict(el=el, cn0_dbhz=cn0, margin_db=cn0 - self.required_cn0())
        if self.tech in ("LORA", "LRFHSS"):
            out["snr_db"] = cn0 - 10 * math.log10(self.rx_bw)
        elif self.front:
            cfg = NB.select(self.front, cn0 - self.g["la_margin_db"])
            out["rate_bps"] = None if cfg is None else self.bits / cfg["airtime_s"]
            out["config"] = None if cfg is None else f"{cfg['alloc']} ITBS{cfg['itbs']} NRU{cfg['nru']} x{cfg['nrep']}"
        else:
            out["rate_bps"] = P.cellular_rate_bps(self.tech, cn0)
        return out

    def rtt_s(self, el):
        return 2 * (G.slant_range_km(self.h, el) + self.feeder_km) / G.C_KMS


def _wait_and_geometry(case, rng):
    """Monte Carlo target: a random device of the schedule grid and a random
    message of it generated inside the arrival window. wait = start time -
    generation time (P01)."""
    tl, dt = case.tl, case.tl["dt"]
    grid = case.schedule_grid()
    lo, hi = case.a0 * dt, (case.a0 + case.n_arr) * dt
    for _ in range(64):
        recs = grid[rng.randint(len(grid))]
        idx = [k for k, r in enumerate(recs) if lo <= r[0] < hi]
        if idx:
            break
    gt, stt, st0 = recs[idx[rng.randint(len(idx))]]
    if stt == "lost":
        return None
    j = int(st0 // dt)
    if stt == "expired":
        return dict(wait=st0 - gt, j=j, expired=True)
    end = tl["pass_end"][j]
    return dict(wait=st0 - gt, j=j, el=tl["el"][j], fd=-case.f * tl["rr_kms"][j] / G.C_KMS,
                fdr=-case.f * tl["rra"][j] / G.C_KMS, left=(end + 1) * dt - st0, expired=False)


def _prach_reps(margin_db):
    need = max(0.0, 21.0 - margin_db)
    reps = 2 ** math.ceil(math.log2(max(1.0, 10 ** (need / 10))))
    return int(min(128, max(1, reps)))


def _gnss_s(case, dev):
    d = E.DEVICES[dev]
    if case.sc["gnss_per_msg"]:
        return d["gnss_hot_s"] if case.sc["interval_s"] < 7200 else d["gnss_warm_s"]
    return d["gnss_warm_s"] * min(1.0, case.sc["interval_s"] / case.g["gnss_validity_s"])


def _looks(airtime, coh):
    return int(min(8, max(1, round(airtime / max(coh, 1e-3)))))


def run_case(stack, scen, stack_over=None, scen_over=None, g_over=None, cache_dir=None,
             keep_samples=False):
    case = Case(stack, scen, stack_over, scen_over, g_over, cache_dir)
    st, sc, g = case.st, case.sc, case.g
    rng = Rng(g["seed"] + 1)
    K = g["n_mc"]
    cap = g["capture_db"]
    tech = case.tech
    causes = {"ok": 0, "snr": 0, "doppler": 0, "collision": 0, "no_coverage": 0, "blocked": 0, "expired": 0, "dl": 0}
    lat, energies, els, cn0s, rates = [], [], [], [], []
    rng_dl = Rng(g["seed"] + 101)          # separate stream for every downlink draw (v1.6)
    lat_conf, dl_snrs = [], []
    samples = []
    for _ in range(K):                                       # pass 1: geometry and link
        geo = _wait_and_geometry(case, rng)
        if geo is None:
            samples.append(None); continue
        if geo["expired"]:
            samples.append(geo); continue
        geo["p"], geo["los"], geo["off"] = case.rx_power_dbm(geo["el"], rng)
        samples.append(geo)
        els.append(geo["el"])
    extra = {}
    dl = sc["deadline_s"]
    discard = g["discard_expired"]
    fallback = 0
    if tech in ("NBIOT", "LTEM") and case.dl_on:             # pass 2: 3GPP transaction with downlink (v1.7)
        R_ = TX.run_cellular_dl(case, samples, rng, rng_dl, keep_samples, (_prach_reps, _gnss_s))
        energies, causes, lat, lat_conf = R_["energies"], R_["causes"], R_["lat"], R_["lat_conf"]
        cn0s.extend(R_["cn0s"]); rates.extend(R_["rates"]); dl_snrs.extend(R_["dl_snrs"])
        marks, extra, cap_hz = R_["marks"], R_["extra"], R_["cap_hz"]
    elif tech in ("NBIOT", "LTEM"):                          # pass 2: 3GPP access, uplink only
        c = P.CELLULAR[tech]
        rach = case.rach
        gnss = _gnss_s(case, "nbiot_ntn")
        req_floor = case.required_cn0()
        dev = E.DEVICES[st["device"]]
        i_tx = E.tx_ma(dev, st["ptx_dbm"])
        v = dev["v"] / 1000.0
        harq_proc = g["harq_proc_s"]
        link = []
        for s in samples:
            if s is None:
                link.append(None); continue
            if s["expired"] or (discard and s["wait"] > dl):            # one expiry rule (N02)
                link.append(dict(ok=False, why="expired")); continue
            cn0_lt = s["p"] - case.n0_eff(s["el"])
            k = g["fade_k_los_db"] if s["los"] else g["fade_k_nlos_db"]
            if case.front:
                cfg = NB.select(case.front, cn0_lt - g["la_margin_db"])
                if cfg is None:
                    link.append(dict(ok=False, why="snr", ce=len(rach["ce"]) - 1)); continue
                scs = 3750.0 if cfg["alloc"] == "1x3.75k" else 15000.0
                t_air, b_hz, req = cfg["airtime_s"], cfg["b_hz"], cfg["cn0_req_dbhz"]
                t_tb, n_tb = cfg["tb_airtime_s"], cfg["n_tb"]
            else:
                r = P.cellular_rate_bps(tech, cn0_lt)
                if r is None:
                    link.append(dict(ok=False, why="snr", ce=len(rach["ce"]) - 1)); continue
                _, t_air, b_hz = P.cellular_resource_hz_s(tech, r, case.bits)
                req, scs = c["ebn0_db"] + 10 * math.log10(r), 15000.0
                t_tb, n_tb = t_air, 1
            fo = g["nbiot_residual_ppm"] * 1e-6 * case.f + abs(s["fdr"]) * g["precomp_update_s"]
            if fo > g["nbiot_max_fo_frac"] * scs:
                link.append(dict(ok=False, why="doppler", ce=len(rach["ce"]) - 1)); continue
            # per-TB HARQ with chase combining (M07, N03): every transport block has its own
            # attempts and feedback; fading is indexed by absolute time in coherence blocks, so
            # retransmissions inside one coherence time see the same channel.
            # one channel clock with random block phase (P03); att_end = end time of every attempt
            # measured from the start of the data phase, used by the executed-state clock (P04)
            spacing = case.rtt_s(s["el"]) + harq_proc
            coh = max(g["coh_s"], 1e-3)
            fades, att_h, ok_h, att_end = {}, 0, True, []
            ph0 = rng.random() * coh
            t_c = 0.0
            for _tb in range(n_tb):
                acc, a_tb, ok_tb = 0.0, 0, False
                while a_tb < g["harq_max"]:
                    a_tb += 1
                    fad = A.faded_gain(rng, fades, ph0 + t_c, ph0 + t_c + t_tb, coh, k)
                    acc += 10 ** ((cn0_lt + 10 * math.log10(max(fad, 1e-12))) / 10)
                    att_end.append(t_c + t_tb)
                    t_c += t_tb + spacing
                    if 10 * math.log10(acc) >= req:
                        ok_tb = True; break
                att_h += a_tb
                if not ok_tb:
                    ok_h = False; break               # message fails; later TBs are not sent
            need = _prach_reps(cn0_lt - req_floor)
            ce = next(i for i, lv in enumerate(rach["ce"]) if lv["reps"] >= need or i == len(rach["ce"]) - 1)
            link.append(dict(ok=True, data_ok=ok_h, attempts=att_h, t_air=t_tb, n_tb=n_tb, res=b_hz * t_tb * att_h,
                             res0=b_hz * t_tb * n_tb, ce=ce, cn0=cn0_lt, att_end=att_end, b_hz=b_hz))
            cn0s.append(cn0_lt)
            if ok_h:
                rates.append(case.bits / t_air)
        # per (elevation bin, offered-load level): access first, then scheduled demand (N01)
        groups = {}
        for s, lk in zip(samples, link):
            if s is None or (not lk["ok"] and lk["why"] == "expired"):
                continue
            lam = case.msg_rate(s["el"], s["j"])
            key = (int(s["el"] // 5) * 5, round(math.log10(max(lam, 1e-9)) * 10))
            s["gkey"] = key
            groups.setdefault(key, []).append((lk, lam))
        cap_hz = st["carriers_per_beam"] * c["carrier_ul_hz"] * (1 - st["ctrl_overhead"])
        state, by_ce, marks = {}, {}, []
        for key, items in groups.items():
            lam = sum(x[1] for x in items) / len(items)
            lks = [x[0] for x in items]
            nce = len(rach["ce"])
            frac = [sum(1 for x in lks if x.get("ce") == i) / len(lks) for i in range(nce)]
            pc = [A.nprach_success(lam * frac[i], rach["ce"][i]["period_s"], rach["ce"][i]["preambles"],
                                   st["rach_max"])[1] for i in range(nce)]
            pacc = [1 - p ** st["rach_max"] for p in pc]
            # data requests come only from devices that pass access and have a feasible configuration;
            # sv = realised service demand (all HARQ attempts) for queue moments, c0 = first-pass
            # resource of the granted configuration, the only cost known when admission happens (M01)
            dreq = [(pacc[x["ce"]], x["res"] / cap_hz, x["res0"] / cap_hz) for x in lks if x["ok"]]
            w_tot = sum(w for w, _, _ in dreq)
            scale = lam / len(lks)
            lam_d = scale * w_tot
            es = sum(w * sv for w, sv, _ in dreq) / w_tot if w_tot > 0 else 0.0
            es2 = sum(w * sv * sv for w, sv, _ in dreq) / w_tot if w_tot > 0 else 0.0
            rho = lam_d * es
            f_cut, c_cut, f_all = 1.0, float("inf"), 1.0
            if rho > g["rho_admit"] and w_tot > 0:
                if g.get("admission", "uniform") == "cheapest_first":
                    # cost tiers by causal grant cost; whole tiers admitted in increasing cost until
                    # rho_admit, the boundary tier admitted with probability f_cut; queue moments use
                    # exactly the admitted population (same f_cut) (M01)
                    tiers = {}
                    for w, sv, c0 in dreq:
                        t = tiers.setdefault(round(c0, 12), [0.0, 0.0, 0.0])
                        t[0] += w; t[1] += w * sv; t[2] += w * sv * sv
                    acc_r, adm_w, adm_s, adm_s2 = 0.0, 0.0, 0.0, 0.0
                    for c0 in sorted(tiers):
                        W, S1, S2 = tiers[c0]
                        load = scale * S1
                        f = 1.0 if acc_r + load <= g["rho_admit"] else (g["rho_admit"] - acc_r) / load
                        acc_r += f * load; adm_w += f * W; adm_s += f * S1; adm_s2 += f * S2
                        if f < 1.0:
                            f_cut, c_cut = f, c0
                            break
                    lam_a, rho_q = scale * adm_w, acc_r
                    es2_a = adm_s2 / adm_w if adm_w > 0 else 0.0
                    admit = adm_w / w_tot
                    qwait = lam_a * es2_a / (2 * (1 - rho_q)) if rho_q < 1 else float("inf")
                else:                                   # uniform random admission (primary baseline)
                    f_all = g["rho_admit"] / rho
                    admit, lam_a = f_all, lam_d * f_all
                    rho_q = lam_a * es
                    qwait = lam_a * es2 / (2 * (1 - rho_q)) if rho_q < 1 else float("inf")
            else:
                admit, rho_q = 1.0, rho
                qwait = lam_d * es2 / (2 * (1 - rho_q)) if rho_q < 1 else float("inf")   # M/G/1 (Pollaczek-Khinchine)
            # downlink load (v1.6): random-access responses for every access attempt (sent before
            # admission), uplink grants for every HARQ attempt and the final message of admitted
            # transactions; downlink is a second server with its own admission room
            p_rar_drop, f_dl, w_dl, rho_dl, rho_dl_c = 0.0, 1.0, 0.0, 0.0, 0.0     # no downlink in this path
            state[key] = dict(rho=rho, rho_admitted=rho_q, admit=admit * f_dl, qwait=qwait, p_coll=pc,
                              f_all=f_all, f_cut=f_cut, c_cut=c_cut, f_dl=f_dl, p_rar_drop=p_rar_drop,
                              w_dl=w_dl, rho_dl=rho_dl, rho_dl_carried=rho_dl_c)
        for s, lk in zip(samples, link):
            if s is None:
                energies.append(0.0); causes["no_coverage"] += 1; lat.append(None); lat_conf.append(None); continue
            if not lk["ok"] and lk["why"] == "expired":
                energies.append(0.0); causes["expired"] += 1; lat.append(None); lat_conf.append(None); continue
            stt = state[s["gkey"]]
            cec = by_ce.setdefault(lk.get("ce", -1), dict(n=0, ok=0, blocked=0))
            cec["n"] += 1
            lv = rach["ce"][lk["ce"]]
            pre = lv["reps"] * rach["preamble_s"]
            rtt = case.rtt_s(s["el"])
            q_e = dev["rx_ma"] * dev["sync_s"] + dev["gnss_ma"] * gnss       # executed-state energy (N08)
            # v1.5.1 causal energy clock: access, queue, data and release are charged only while the
            # contact lasts and the message is not expired (time measured from transaction start)
            lim = min(s["left"], (dl - s["wait"]) if discard else float("inf")) - dev["sync_s"] - gnss
            if not lk["ok"]:                                                  # below floor or frequency limit
                d_att = 0.5 * lv["period_s"] + pre + rtt + rach["rar_window_s"] + 0.5 * rach["backoff_s"]
                n_exec = min(st["rach_max"], math.ceil(lim / d_att)) if lim > 0 else 0
                q_e += n_exec * (i_tx * pre + dev["rx_ma"] * rach["rar_window_s"])
                energies.append(v * q_e); causes[lk["why"]] += 1; lat.append(None); lat_conf.append(None); continue
            t_acc, att, ok, n_exec = 0.0, 0, False, 0
            while att < st["rach_max"]:                # uplink random draws unchanged from v1.5
                att += 1
                if t_acc < lim:
                    n_exec += 1
                t_acc += rng.random() * lv["period_s"] + pre + rtt + rach["rar_window_s"]
                if rng.random() >= stt["p_coll"][lk["ce"]]:
                    ok = True; break
                t_acc += rng.random() * rach["backoff_s"]
            q_e += n_exec * (i_tx * pre + dev["rx_ma"] * rach["rar_window_s"])
            access_late = t_acc > lim
            if not ok:
                causes["collision"] += 1
                energies.append(v * q_e); lat.append(None); lat_conf.append(None); continue
            c0 = round(lk["res0"] / cap_hz, 12)
            f_adm = stt["f_all"] if c0 < stt["c_cut"] else (stt["f_cut"] if c0 == stt["c_cut"] else 0.0)
            pre_t = dev["sync_s"] + gnss + t_acc
            air_t = lk["attempts"] * lk["t_air"] + (lk["attempts"] - 1) * (rtt + harq_proc) + rtt
            mk = dict(el=s["el"], j=s["j"], wait=s["wait"], pre=pre_t, air=air_t, svc=lk["res"] / cap_hz,
                      svc0=lk["res0"] / cap_hz,
                      attempts=lk["attempts"], n_tb=lk["n_tb"],
                      left=s["left"], data_ok=lk["data_ok"]) if keep_samples else None
            if f_adm < 1.0 and rng.random() >= f_adm:
                if mk is not None:
                    mk.update(sched="blocked", qw=None); marks.append(mk)
                energies.append(v * q_e); causes["blocked"] += 1; cec["blocked"] += 1; lat.append(None)
                lat_conf.append(None); continue
            qw = stt["qwait"] if stt["qwait"] != float("inf") else s["left"]
            att_end = list(lk["att_end"])
            # executed-state clock (P04): data attempts run only while the contact lasts and the
            # message is not expired; only executed attempts are charged (energy) and counted
            t_pre = dev["sync_s"] + gnss + t_acc + qw
            avail_c = s["left"] - t_pre
            avail_d = (dl - s["wait"] - t_pre) if discard else float("inf")
            avail = min(avail_c, avail_d)
            n_a = sum(1 for te in att_end if te <= avail)
            t_data = (att_end[-1] + rtt) if att_end else 0.0
            complete = n_a == lk["attempts"] and t_data <= avail
            if not access_late:
                if not st["edt"]:
                    q_e += dev["rx_ma"] * dev["setup_extra_rx_s"] + i_tx * dev["setup_extra_tx_s"]
                q_e += dev["idle_ma"] * min(qw, max(lim - t_acc, 0.0))
                q_e += n_a * (i_tx * lk["t_air"] + dev["rx_ma"] * (rtt + harq_proc))
                if n_a < len(att_end):                               # attempt cut by contact end or expiry
                    t0 = att_end[n_a] - lk["t_air"]
                    if avail > t0:
                        q_e += i_tx * (min(avail, att_end[n_a]) - t0)
                if n_a > 0:                                          # release only after data was sent
                    q_e += dev["rx_ma"] * dev["release_rai_s"] if st["rai"] else dev["idle_ma"] * dev["inactivity_s"]
            energies.append(v * q_e)
            transaction = t_pre + t_data
            if mk is not None:
                fit = transaction <= s["left"]
                mk.update(qw=qw, sched=("late_contact" if not fit else
                                        ("late_deadline" if s["wait"] + transaction > dl else "served")))
                marks.append(mk)
            if not complete:
                why = "no_coverage" if avail_c <= avail_d else "expired"
                causes[why] += 1; lat.append(None); lat_conf.append(None); continue
            if not lk["data_ok"]:
                causes["snr"] += 1; lat.append(None); lat_conf.append(None); continue
            d = s["wait"] + transaction + (0.0 if st.get("payload") == "transparent" else g["ground_delay_s"])
            causes["ok"] += 1; lat.append(d)
            lat_conf.append(d)
            if d <= dl:
                cec["ok"] += 1
        allst = list(state.values())
        extra = dict(rho_max=max((x["rho"] for x in allst), default=0.0),
                     rho_dl_max=max((x["rho_dl"] for x in allst), default=0.0),
                     rar_drop_max=max((x["p_rar_drop"] for x in allst), default=0.0),
                     dl_admission_min=min((x["f_dl"] for x in allst), default=1.0),
                     dl_wait_max_s=max((x["w_dl"] for x in allst), default=0.0),
                     admitted_fraction_min=min((x["admit"] for x in allst), default=1.0),
                     rho_admitted_max=max((x["rho_admitted"] for x in allst), default=0.0),
                     admission=g.get("admission", "uniform"),
                     on_time_by_ce={str(kk): dict(share=vv["n"] / K, on_time=vv["ok"] / max(vv["n"], 1),
                                                  blocked=vv["blocked"] / max(vv["n"], 1))
                                    for kk, vv in sorted(by_ce.items())},
                     p_preamble_collision_max=max((max(x["p_coll"]) for x in allst), default=0.0),
                     burst_rate_bps=(sum(rates) / len(rates)) if rates else None,
                     nbiot_model=g["nbiot_model"] if tech == "NBIOT" else None,
                     nbiot_calibration=g["nbiot_calibration"] if tech == "NBIOT" else None,
                     nbiot_objective=g.get("nbiot_objective", "resource") if tech == "NBIOT" else None)
    else:                                                    # pass 2: LoRa / LR-FHSS
        copies = st.get("copies", 1)
        dcl = st.get("duty_cycle_limit")
        gap = case.gap
        # Class A (LoRaWAN TS001-1.0.4, 3.3): after every uplink copy the device opens RX1 and, unless a valid
        # downlink arrived in RX1, RX2; an empty window costs its preamble-detection time at its own rate (v1.9)
        rxw = sum(g["rx_window_symbols"] * P.lora_symbol_s(w["sf"]) for w in case.ack_win)
        e_cp = [0.0] + [E.lora_msg_energy_j(st["device"], st["ptx_dbm"], case.toa, c_, sc["gnss_per_msg"], rxw)
                        for c_ in range(1, copies + 1)]
        info = []                                   # per-sample record for the confirmed mode (v1.6)
        for s in samples:
            if s is None:
                energies.append(0.0); causes["no_coverage"] += 1; lat.append(None); info.append(None); continue
            if s["expired"] or (discard and s["wait"] > dl):                 # expiry after every deferral (M04)
                energies.append(0.0); causes["expired"] += 1; lat.append(None); info.append(None); continue
            el = s["el"]
            n0e = case.n0_eff(el)
            lam = case.msg_rate(el, s["j"])
            pool = case.pool(el)
            p_mw = 10 ** (s["p"] / 10)
            # executed copies (P04): copies start only inside the contact and before expiry
            lim = min(s["left"], (dl - s["wait"]) if discard else float("inf"))
            n_cp = max(1, min(copies, 1 + int(max(lim - case.toa, 0.0) // (case.toa + gap))))
            energies.append(e_cp[n_cp])
            fades, coh = {}, max(g["coh_s"], 1e-3)
            ph0 = rng.random() * coh
            offset = abs(s["fd"]) + g["osc_ppm"] * 1e-6 * case.f
            if tech == "LORA":
                dop_ok = P.lora_doppler_ok(st["sf"], 125e3, offset, s["fdr"])
            else:
                dop_ok = P.lrfhss_doppler_ok(s["fdr"]) and (g["lrfhss_acq_hz"] is None or offset <= g["lrfhss_acq_hz"])
            if not dop_ok:
                # the packet was transmitted: it stays in the denominator of the acknowledgement demand (v1.9)
                causes["doppler"] += 1; lat.append(None)
                info.append(dict(s=s, ok=False, n_cp=n_cp, lam=lam, flags=None, t0=0.0, t_end=case.toa, dop=True,
                                 gkey=(int(el // 5) * 5, round(math.log10(max(lam, 1e-9)) * 10))))
                continue
            ok, cause, k_ok, flags = False, "snr", 0, None
            k = g["fade_k_los_db"] if s["los"] else g["fade_k_nlos_db"]
            for kcp in range(n_cp):
                t_k = ph0 + kcp * (case.toa + gap)              # one channel clock for all copies (P03)
                if tech == "LORA":
                    fad = 10 * math.log10(max(A.faded_gain(rng, fades, t_k, t_k + case.toa, coh, k), 1e-12))
                    snr = s["p"] + fad - n0e - 10 * math.log10(125e3)
                    ok, cause = A.lora_attempt(rng, snr, case.snr_req, p_mw * 10 ** (fad / 10),
                                               lam / st["channels"] * 2 * case.toa, pool, cap)
                else:
                    snr = s["p"] - n0e - 10 * math.log10(P.LRFHSS_OBW_HZ)
                    if g["lrfhss_model"] == "packet":
                        res_ = A.lrfhss_attempt_packet(rng, snr, case.frame, p_mw, lam, pool, cap, k,
                                                       n_grids=case.frame["C"] // case.frame["grid"],
                                                       coh_s=g["coh_s"], fades=fades, t_start=t_k,
                                                       return_flags=case.dl_on)
                        ok, cause, fb = res_[:3]
                        flags = res_[3] if case.dl_on else None
                        fallback += fb
                    else:
                        a_h, a_f = A.lrfhss_overlap_means(lam, case.frame)
                        ok, cause = A.lrfhss_attempt(rng, snr, case.frame, p_mw, a_h, a_f, pool, cap, k)
                cn0s.append(snr + 10 * math.log10(case.rx_bw))
                if ok:
                    k_ok = kcp; break
            t_tx = k_ok * (case.toa + gap) + case.toa             # backlog already inside s["wait"] (M04)
            if ok and t_tx > s["left"]:
                ok, cause = False, "no_coverage"
            if ok and discard and s["wait"] + t_tx > dl:
                ok, cause = False, "expired"
            if ok:
                causes["ok"] += 1
                lat.append(s["wait"] + t_tx + (g["ground_delay_s"] if st.get("payload") == "regenerative" else case.rtt_s(el) / 2))
            else:
                causes[cause] += 1; lat.append(None)
            info.append(dict(s=s, ok=ok, n_cp=n_cp, lam=lam, gkey=(int(el // 5) * 5, round(math.log10(max(lam, 1e-9)) * 10)),
                             flags=flags if ok else None, t0=k_ok * (case.toa + gap), t_end=t_tx))
        # ---- confirmed mode (v1.7): one transmitter calendar for RX1/RX2 acknowledgements and blanking
        lat_conf, e_conf, lat_cmode, ack_x = [], [], [], {}
        if case.dl_on:
            C_ = TX.run_lora_confirmed(case, info, lat, energies, rng_dl)
            lat_conf, e_conf, lat_cmode, ack_x = C_["lat_conf"], C_["e_conf"], C_["lat_cmode"], C_["extra"]
            nbt = int(g.get("lora_nbtrans", 1))
            if nbt > 1:                                      # v1.10: confirmed uplinks with retransmission
                R_ = RT.run_lora_confirmed_retx(case, samples, nbt)
                lat_conf, e_conf, lat_cmode = R_["lat_conf"], R_["e_conf"], R_["lat_cmode"]
                ack_x.update(R_["extra"])
            dl_snrs.extend(C_["dl_snrs"])
        extra = dict(toa_s=case.toa, device_duty_cycle=case.toa * copies / sc["interval_s"],
                     duty_cycle_compliant=(case.toa * copies / sc["interval_s"] <= dcl) if dcl else None,
                     duty_cycle_note=("1 % applies within 868.0-868.6 MHz (TDRA SRD table); channels outside "
                                      "that sub-band need their own limit") if dcl else None,
                     lrfhss_model=g["lrfhss_model"] if tech == "LRFHSS" else None,
                     lrfhss_marginal_fallback_fraction=(fallback / max(1, K)) if tech == "LRFHSS" else None)
        if tech == "LRFHSS":
            extra["frame"] = case.frame
        if case.dl_on:
            on_c = sum(1 for x in lat_cmode if x is not None and x <= sc["deadline_s"]) / K
            extra.update(dl_sf=case.sf_dl, ack_airtime_s=case.t_ack, **ack_x,
                         pdr_deadline_confirmed_mode=on_c,
                         energy_per_msg_confirmed_j=sum(e_conf) / K if e_conf else None)
    # ---------------------------------------------------------------- KPIs
    assert len(energies) == K and len(lat) == K, "energy and latency ledgers must cover every generated message"
    delivered = [x for x in lat if x is not None]
    in_deadline = [x for x in delivered if x <= sc["deadline_s"]]
    srt = sorted(delivered)
    q = lambda p: srt[min(len(srt) - 1, int(p * len(srt)))] if srt else None
    e_mean = sum(energies) / len(energies) if energies else 0.0
    pdr = len(delivered) / K
    msgs_day = 86400.0 / sc["interval_s"]
    n_cell, a_cell = case.devices_in_cell(45.0)
    bat, lim = E.battery_years(st["device"], e_mean, msgs_day, g["battery_mah"], g["battery_v"],
                               calendar_years=g["calendar_life_years"])
    on_time = len(in_deadline) / K
    alloc = st.get("alloc_hz")
    if case.dl_on:
        if tech in ("NBIOT", "LTEM"):
            extra["pdr_deadline_confirmed_mode"] = on_time
        conf_ok = sum(1 for x in lat_conf if x is not None and x <= sc["deadline_s"])
        dsr = sorted(dl_snrs)
        extra.update(pdr_confirmed_deadline=conf_ok / K, pdr_confirmed_deadline_ci95=wilson(conf_ok, K),
                     dl=dict(f_mhz=case.f_dl / 1e6, eirp_density_dbw_mhz=case.dl_eirp_dbw_mhz,
                             eirp_dbm=case.dl_eirp_dbm, bw_hz=case.dl_bw,
                             noise_dbm=case.dl_n_dbm, snr_median_db=dsr[len(dsr) // 2] if dsr else None,
                             snr_p10_db=dsr[int(0.1 * len(dsr))] if dsr else None,
                             snr_median_30deg_los_db=case.dl_snr_median(30.0)))
    lam45 = case.msg_rate(45.0)
    out = dict(
        stack=case.stack_key, scenario=case.scen_key, model=st["model"], label=st["label"],
        tech=tech, f_mhz=case.f / 1e6, antenna=case.ant.summary(), payload=st.get("payload"),
        constellation=dict(case.const, key=st["const"]), coverage=case.cov,
        device_eirp_dbm=case.eirp_dev, propagation_allowances_db=case.allow,
        eirp_dbm=case.eirp, n0_dbm_hz=case.n0,
        noise_rise_db_at_45=I.noise_rise_db(case.i0(45.0), case.n0),
        devices_in_cell_at_45=n_cell, cell_area_km2_at_45=a_cell, beam_duty=case.beam_duty,
        traffic_model=g["traffic_model"], expired_fraction=case.profile()["expired_frac"],
        msgs_per_s_per_beam=lam45,
        delivery_basis=("uplink reception at satellite/gateway; 3GPP access and grants need the downlink; "
                        "pdr_confirmed_deadline also needs the acknowledgement" if case.dl_on else
                        "uplink reception at satellite/gateway (no downlink, no ACK)"),
        pdr=pdr, pdr_ci95=wilson(len(delivered), K),
        pdr_deadline=on_time, pdr_deadline_ci95=wilson(len(in_deadline), K),
        causes={k: v / K for k, v in causes.items()},
        latency_mean_s=(sum(delivered) / len(delivered)) if delivered else None,
        latency_p50_s=q(0.5), latency_p95_s=q(0.95),
        energy_per_msg_j=e_mean, energy_per_delivered_j=(e_mean / pdr) if pdr > 0 else None,
        energy_per_on_time_j=(e_mean / on_time) if on_time > 0 else None,
        battery_years=bat, battery_limited_by=lim,
        alloc_hz=alloc,
        on_time_msgs_per_s_per_mhz=(n_cell / sc["interval_s"] * on_time / (alloc / 1e6)) if alloc else None,
        mean_tx_elev_deg=(sum(els) / len(els)) if els else None,
        median_cn0_dbhz=sorted(cn0s)[len(cn0s) // 2] if cn0s else None,
        energy_basis="generated", n_mc=K, seed=g["seed"], model_version=MODEL_VERSION, **extra)
    if keep_samples:
        out["latencies"] = lat
        if case.dl_on:
            out["latencies_confirmed"] = lat_conf
        if tech in ("NBIOT", "LTEM"):
            out["sched_marks"] = marks
            out["cap_hz"] = cap_hz
        out["elevations"] = els
    return out


def margin_curve(stack, scen, elevs=None, los=True, **kw):
    case = Case(stack, scen, **kw)
    elevs = elevs or list(range(10, 91, 5))
    return [case.margin_at(e, los) for e in elevs]
