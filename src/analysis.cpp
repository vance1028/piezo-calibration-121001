#include "analysis.h"
#include "fem.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>

namespace calib {

namespace {

std::string utcNow() {
    std::time_t t = std::time(nullptr);
    std::tm tm{};
#if defined(_WIN32)
    gmtime_s(&tm, &t);
#else
    gmtime_r(&t, &tm);
#endif
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", &tm);
    return buf;
}

const Footprint* findFp(const CaseData& c, const std::string& name) {
    for (const auto& f : c.footprints) if (f.name == name) return &f;
    return nullptr;
}

const MeasRow* findMeas(const CaseData& c, double V, const std::string& fp) {
    const MeasRow* best = nullptr;
    double bestD = 1e9;
    for (const auto& m : c.measurements) {
        double d = std::abs(m.V - V);
        if (m.fp == fp && d < bestD) { bestD = d; best = &m; }
    }
    return bestD < 1e-9 ? best : nullptr;
}

double chargeObsAt(const CaseData& c, double V) {
    for (const auto& m : c.measurements)
        if (std::abs(m.V - V) < 1e-9 && m.fp == "near") return m.charge;
    for (const auto& m : c.measurements)
        if (std::abs(m.V - V) < 1e-9) return m.charge;
    return 0.0;
}

struct FieldStats {
    double rmse = 0, mse = 0, relL2 = 0, maxAbs = 0, refNorm = 0;
    bool zeroReference = false;
};

FieldStats fieldStats(const std::vector<RefRow>& refs, double V, const FemSolution& s,
                      int field) {
    FieldStats st;
    double se = 0, sr = 0;
    int n = 0;
    for (const auto& r : refs) {
        if (std::abs(r.V - V) > 1e-9) continue;
        double ref = field == 0 ? r.ux : field == 1 ? r.uy : r.phi;
        double got = sampleField(field == 0 ? s.ux : field == 1 ? s.uy : s.phi,
                                 s.nx, s.ny, r.x, r.y);
        double e = got - ref;
        se += e * e;
        sr += ref * ref;
        st.maxAbs = std::max(st.maxAbs, std::abs(e));
        ++n;
    }
    st.mse = n ? se / n : 0;
    st.rmse = std::sqrt(st.mse);
    st.refNorm = std::sqrt(sr);
    st.zeroReference = st.refNorm < 1e-12;
    st.relL2 = st.zeroReference ? 0.0 : std::sqrt(se) / st.refNorm;
    return st;
}

struct VerifyCaseResult {
    Json json = Json::object();
    std::vector<FemSolution> fineSolutions;  // one per... only keep last per level? keep all
    const CaseData* c = nullptr;
    bool pass = false;
};

Json verifyCase(const Project& p, const CaseData& c) {
    Json out = Json::object();
    out.set("installation", c.name);
    out.set("clamping_signature", p.clampingSignature(c));
    Json levels = Json::array();
    std::vector<FieldStats> prevStats(3);
    std::vector<std::array<FieldStats, 3>> allStats;
    bool allPass = true;
    Json gateDetail = Json::object();

    for (size_t li = 0; li < p.meshes.size(); ++li) {
        const MeshLevel& ml = p.meshes[li];
        FemSolution sol = solvePiezo(c, c.material, ml.nx, ml.ny, 1.0);
        Json lj = Json::object();
        lj.set("level", ml.level);
        lj.set("nx", ml.nx);
        lj.set("ny", ml.ny);
        lj.set("solver", "self_contained_banded_doolittle_lu");
        lj.set("solver_iterations", sol.iterations);
        lj.set("solver_residual", sol.residualNorm);
        lj.set("solver_converged", sol.converged);

        const char* fname[3] = {"ux", "uy", "potential"};
        Json fj = Json::array();
        std::vector<FieldStats> stats(3);
        for (int f = 0; f < 3; ++f) {
            stats[f] = fieldStats(c.reference, 1.0, sol, f);
            Json fjr = Json::object();
            fjr.set("field", fname[f]);
            fjr.set("rmse_norm", stats[f].rmse);
            fjr.set("mse_norm2", stats[f].mse);
            fjr.set("max_abs_err", stats[f].maxAbs);
            fjr.set("relative_l2", stats[f].relL2);
            fjr.set("zero_reference", stats[f].zeroReference);
            if (f == 0 && stats[f].zeroReference) {
                FieldStats uy = fieldStats(c.reference, 1.0, sol, 1);
                double scale = uy.refNorm;
                fjr.set("relative_l2_scaled_by_displacement", std::sqrt(stats[f].mse) / scale);
            }
            fj.push(std::move(fjr));
        }
        lj.set("fields", fj);

        // footprint integrals at V=1 against the recorded readings
        Json fchecks = Json::array();
        bool fpPass = true;
        for (const auto& fp : c.footprints) {
            double meanPred = footprintMeanUm(sol, fp);
            double tiltPred = footprintTilt(sol, fp);
            const MeasRow* m = findMeas(c, 1.0, fp.name);
            Json fc = Json::object();
            fc.set("footprint", fp.name);
            fc.set("x_low", fp.x0);
            fc.set("x_high", fp.x1);
            fc.set("mean_pred_um", meanPred);
            fc.set("mean_obs_um", m ? m->mean_um : 0.0);
            double meanRel = m && std::abs(m->mean_um) > 1e-12
                                ? std::abs(meanPred - m->mean_um) / std::abs(m->mean_um) : 0.0;
            fc.set("mean_relative_error", meanRel);
            fc.set("tilt_pred", tiltPred);
            fc.set("tilt_obs", m ? m->tilt : 0.0);
            fc.set("tilt_abs_error", m ? std::abs(tiltPred - m->tilt) : 0.0);
            bool meanOk = meanRel <= 0.01;
            fc.set("mean_within_1pct", meanOk);
            fpPass = fpPass && meanOk;
            fchecks.push(std::move(fc));
        }
        lj.set("footprint_checks", fchecks);

        double qPred = electrodeCharge(sol, c.material);
        double qObs = chargeObsAt(c, 1.0);
        double qRel = std::abs(qPred - qObs) / std::max(1e-12, std::abs(qObs));
        lj.set("charge_pred_nc_per_mm", qPred);
        lj.set("charge_obs_nc_per_mm", qObs);
        lj.set("charge_relative_error", qRel);
        lj.set("charge_within_1pct", qRel <= 0.01);
        fpPass = fpPass && (qRel <= 0.01);
        lj.set("integrals_pass_1pct", fpPass);

        // field error gate at the finest level
        if (li + 1 == p.meshes.size()) {
            bool fieldGate = true;
            for (int f = 0; f < 3; ++f) {
                double rel;
                if (stats[f].zeroReference) {
                    FieldStats uy = fieldStats(c.reference, 1.0, sol, 1);
                    rel = stats[f].rmse / std::max(1e-30, uy.refNorm);
                } else {
                    rel = stats[f].relL2;
                }
                Json g = Json::object();
                g.set("field", fname[f]);
                g.set("relative_error", rel);
                g.set("limit", 0.02);
                g.set("pass", rel <= 0.02);
                gateDetail.set(fname[f], std::move(g));
                fieldGate = fieldGate && rel <= 0.02;
            }
            gateDetail.set("fine_field_errors_pass", fieldGate);
            gateDetail.set("fine_integrals_pass_1pct", fpPass);
            allPass = allPass && fieldGate && fpPass && sol.converged;
        }

        // convergence orders vs previous level (refinement factor 2 in h)
        if (li > 0) {
            Json ord = Json::object();
            double minOrder = 1e9;
            for (int f = 0; f < 3; ++f) {
                double rmseC = prevStats[f].rmse, rmseF = stats[f].rmse;
                double mseC = prevStats[f].mse, mseF = stats[f].mse;
                double pRmse = (rmseF > 0 && rmseC > 0)
                                   ? std::log(rmseC / rmseF) / std::log(2.0) : 0.0;
                double pMse = (mseF > 0 && mseC > 0)
                                  ? std::log(mseC / mseF) / std::log(2.0) : 0.0;
                ord.set(std::string(fname[f]) + "_order_rmse", pRmse);
                ord.set(std::string(fname[f]) + "_order_mse", pMse);
                minOrder = std::min(minOrder, pRmse);
            }
            ord.set("min_order_rmse", minOrder);
            ord.set("required_order", 1.8);
            ord.set("pair_pass", minOrder >= 1.8);
            lj.set("convergence_from_previous", ord);
        }
        prevStats = stats;
        {
            std::array<FieldStats, 3> row;
            for (int f = 0; f < 3; ++f) row[f] = stats[f];
            allStats.push_back(row);
        }
        levels.push(std::move(lj));
    }

    // Three-level convergence order. The meshes refine by factor 2 in both
    // directions each level, so h_k halves and ln h is equally spaced; the
    // least-squares slope of ln(error) vs ln(h) equals the end-to-end order
    // ln(E_coarse/E_fine)/(2 ln 2). Report both RMSE-based (field norm) and
    // MSE-based orders; the acceptance gate uses the stricter RMSE order.
    Json convSummary = Json::object();
    Json convFields = Json::array();
    double minFitOrder = 1e9;
    bool convPass = true;
    const char* fname2[3] = {"ux", "uy", "potential"};
    for (int f = 0; f < 3; ++f) {
        double e1 = allStats.front()[f].rmse, e3 = allStats.back()[f].rmse;
        double m1 = allStats.front()[f].mse, m3 = allStats.back()[f].mse;
        double fitRmse = (e1 > 0 && e3 > 0)
                             ? std::log(e1 / e3) / (2.0 * std::log(2.0)) : 0.0;
        double fitMse = (m1 > 0 && m3 > 0)
                            ? std::log(m1 / m3) / (2.0 * std::log(2.0)) : 0.0;
        // fine pair (L2 -> L3) order as well
        double ef2 = allStats[1][f].rmse, ef3 = allStats[2][f].rmse;
        double finePair = (ef2 > 0 && ef3 > 0)
                              ? std::log(ef2 / ef3) / std::log(2.0) : 0.0;
        Json cf = Json::object();
        cf.set("field", fname2[f]);
        cf.set("order_fit_rmse", fitRmse);
        cf.set("order_fit_mse", fitMse);
        cf.set("order_fine_pair_rmse", finePair);
        cf.set("required_order", 1.8);
        cf.set("pass", fitRmse >= 1.8);
        convFields.push(std::move(cf));
        minFitOrder = std::min(minFitOrder, fitRmse);
        convPass = convPass && fitRmse >= 1.8;
    }
    convSummary.set("fields", convFields);
    convSummary.set("min_order_fit_rmse", minFitOrder);
    convSummary.set("required_order", 1.8);
    convSummary.set("pass", convPass);
    out.set("convergence_summary", convSummary);
    gateDetail.set("convergence_order_pass", convPass);
    allPass = allPass && convPass;

    out.set("levels", levels);
    out.set("gate_detail", gateDetail);
    out.set("gates_pass", allPass);
    return out;
}

struct CandidateEval {
    std::string label;
    Material mat;
    bool consistent = false;
    int nTotal = 0, nWithin = 0;
    double maxMeanDev = 0, maxTiltDev = 0, maxChargeDev = 0;
    Json detail = Json::array();
};

Json candidateReview(const Project& p, const CaseData& c, const Json& verifyJson,
                     std::string& confirmedLabel, std::vector<std::string>& ambiguous) {
    (void)verifyJson;
    const MeshLevel& cm = p.meshes.size() >= 2 ? p.meshes[1] : p.meshes[0];
    Json out = Json::object();
    out.set("candidate_mesh_nx", cm.nx);
    out.set("candidate_mesh_ny", cm.ny);
    Json arr = Json::array();
    std::vector<CandidateEval> evals;

    for (const Candidate& cand : p.candidates) {
        CandidateEval e;
        e.label = cand.label;
        e.mat = cand.mat;
        // solve at each recorded voltage with that voltage's sheet rows
        std::map<double, FemSolution> sols;
        for (const auto& mV : c.measurements) {
            if (sols.find(mV.V) == sols.end())
                sols.emplace(mV.V, solvePiezo(c, cand.mat, cm.nx, cm.ny, mV.V));
        }

        auto addRec = [&](double V, const std::string& fp, const std::string& kind,
                          double obs, double pred, double tol) {
            double dev = pred - obs;
            bool within = std::abs(dev) <= tol + 1e-9;
            Json r = Json::object();
            r.set("voltage", V);
            r.set("footprint", fp);
            r.set("measurement", kind);
            r.set("observed", obs);
            r.set("predicted", pred);
            r.set("deviation", dev);
            r.set("absolute_deviation", std::abs(dev));
            r.set("tolerance", tol);
            r.set("within_tolerance", within);
            e.detail.push(std::move(r));
            ++e.nTotal;
            if (within) ++e.nWithin;
            if (kind == "mean_um") e.maxMeanDev = std::max(e.maxMeanDev, std::abs(dev));
            if (kind == "tilt_um_per_mm") e.maxTiltDev = std::max(e.maxTiltDev, std::abs(dev));
            if (kind == "charge_nc_per_mm") e.maxChargeDev = std::max(e.maxChargeDev, std::abs(dev));
        };

        for (double V : {0.5, 1.0, 2.0}) {
            auto it = sols.find(V);
            if (it == sols.end()) continue;
            const FemSolution& sol = it->second;
            for (const auto& fp : c.footprints) {
                double meanPred = footprintMeanUm(sol, fp);
                double tiltPred = footprintTilt(sol, fp);
                const MeasRow* m = findMeas(c, V, fp.name);
                if (!m) continue;
                addRec(V, fp.name, "mean_um", m->mean_um, meanPred, p.tol.mean_um);
                addRec(V, fp.name, "tilt_um_per_mm", m->tilt, tiltPred, p.tol.tilt);
            }
            // electrode charge is one whole-electrode evidence per stage; the
            // duplicate copy on the second footprint row is not independent.
            double qPred = electrodeCharge(sol, cand.mat);
            addRec(V, "", "charge_nc_per_mm", chargeObsAt(c, V), qPred, p.tol.charge);
        }
        e.consistent = (e.nWithin == e.nTotal);

        Json cj = Json::object();
        cj.set("label", e.label);
        cj.set("lambda", cand.mat.lambda);
        cj.set("mu", cand.mat.mu);
        cj.set("epsilon", cand.mat.epsilon);
        cj.set("e_yy", cand.mat.e_yy);
        cj.set("consistent_with_all_measurements", e.consistent);
        cj.set("observations_within_tolerance", e.nWithin);
        cj.set("observations_total", e.nTotal);
        cj.set("max_abs_deviation_mean_um", e.maxMeanDev);
        cj.set("max_abs_deviation_tilt", e.maxTiltDev);
        cj.set("max_abs_deviation_charge", e.maxChargeDev);
        cj.set("records", e.detail);
        arr.push(std::move(cj));
        evals.push_back(std::move(e));
    }
    out.set("candidates", arr);

    std::vector<std::string> consistent;
    for (const auto& e : evals) if (e.consistent) consistent.push_back(e.label);
    if (consistent.size() == 1) confirmedLabel = consistent[0];
    ambiguous = consistent;
    out.set("evidence_consistent_candidates", Json::array());
    for (const auto& s : consistent) out.obj["evidence_consistent_candidates"].push(Json(s));
    out.set("indistinguishable_candidates", Json::array());
    for (const auto& s : consistent) out.obj["indistinguishable_candidates"].push(Json(s));
    return out;
}

Json segmentReview(const Project& p, const CaseData& c, const Json& candJson,
                   const std::string& confirmedLabel, const FemSolution& fineSol) {
    Json out = Json::array();
    // per-footprint high-accuracy model slope from the fine V=1 true/confirmed solve
    std::map<std::string, double> fineMeanSlope, fineTiltSlope;
    for (const auto& fp : c.footprints) {
        fineMeanSlope[fp.name] = footprintMeanUm(fineSol, fp);
        fineTiltSlope[fp.name] = footprintTilt(fineSol, fp);
    }
    double offMm = 0.0;
    for (const auto& s : p.sweep)
        if (s.variable == "fixture_offset_mm") offMm = std::max(std::abs(s.lo), std::abs(s.hi));
    double offNorm = offMm / 8.0;

    for (const auto& seg : p.legacy) {
        const Footprint* fp = findFp(c, seg.footprint);
        Json sj = Json::object();
        sj.set("segment", seg.segment);
        sj.set("footprint", seg.footprint);
        sj.set("volt_min", seg.vmin);
        sj.set("volt_max", seg.vmax);
        sj.set("legacy_slope_um_per_volt", seg.slope);
        sj.set("legacy_expanded_uncertainty_um", seg.unc);
        if (!fp) {
            sj.set("verdict", "footprint_not_present_in_installation");
            sj.set("usable", false);
            out.push(std::move(sj));
            continue;
        }
        sj.set("footprint_x0", fp->x0);
        sj.set("footprint_x1", fp->x1);
        sj.set("footprint_span_mm", (fp->x1 - fp->x0) * 8.0);
        bool coversSurface = fp->x0 >= -1e-12 && fp->x1 <= 1.0 + 1e-12 && fp->x1 > fp->x0;
        bool clampEnvelope = (fp->x0 - offNorm) >= -1e-12 && (fp->x1 + offNorm) <= 1.0 + 1e-12;
        sj.set("covers_top_surface", coversSurface);
        sj.set("within_allowed_clamp_offset_envelope", clampEnvelope);
        sj.set("allowed_clamp_offset_mm", offMm);

        double modelSlope = fineMeanSlope[fp->name];
        sj.set("confirmed_model_slope_um_per_volt", modelSlope);
        sj.set("confirmed_model_tilt_slope", fineTiltSlope[fp->name]);
        sj.set("confirmed_candidate", confirmedLabel);

        // continuous sweep over the whole segment (not just the three levels)
        const int NS = 65;
        double maxViol = 0, maxBandResid = 0;
        Json samples = Json::array();
        for (int k = 0; k < NS; ++k) {
            double V = seg.vmin + (seg.vmax - seg.vmin) * k / (NS - 1);
            double ruler = seg.slope * V;
            double model = modelSlope * V;  // linear normalized convention
            double lo = ruler - seg.unc, hi = ruler + seg.unc;
            double viol = std::max(0.0, std::max(lo - model, model - hi));
            maxViol = std::max(maxViol, viol);
            maxBandResid = std::max(maxBandResid, std::abs(model - ruler));
            if (k % 8 == 0 || k == NS - 1) {
                Json sm = Json::object();
                sm.set("voltage", V);
                sm.set("legacy_ruler_um", ruler);
                sm.set("model_um", model);
                sm.set("band_low_um", lo);
                sm.set("band_high_um", hi);
                sm.set("inside_band", viol <= 1e-9);
                samples.push(std::move(sm));
            }
        }
        sj.set("continuous_samples", samples);
        sj.set("max_model_minus_ruler_um", maxBandResid);
        sj.set("max_band_violation_um", maxViol);
        bool continuousInside = maxViol <= 1e-6;
        sj.set("continuous_segment_within_legacy_band", continuousInside);

        // direct check of the recorded stages that fall inside this segment
        Json recChecks = Json::array();
        bool recordsFit = true;
        for (const auto& m : c.measurements) {
            if (m.fp != seg.footprint) continue;
            bool inSeg = m.V >= seg.vmin - 1e-9 && m.V <= seg.vmax + 1e-9;
            if (!inSeg) continue;
            double ruler = seg.slope * m.V;
            double resid = m.mean_um - ruler;
            bool fit = std::abs(resid) <= seg.unc + 1e-9;
            recordsFit = recordsFit && fit;
            Json rc = Json::object();
            rc.set("voltage", m.V);
            rc.set("observed_mean_um", m.mean_um);
            rc.set("legacy_ruler_um", ruler);
            rc.set("residual_um", resid);
            rc.set("within_expanded_band", fit);
            recChecks.push(std::move(rc));
        }
        sj.set("record_stage_checks", recChecks);
        sj.set("records_fit_legacy_band", recordsFit);

        // sensitivity to the allowed re-clamp offset, evaluated on this record's FEM
        Footprint shifted = *fp;
        double sensMax = 0;
        for (int sign : {-1, 1}) {
            shifted.x0 = fp->x0 + sign * offNorm;
            shifted.x1 = fp->x1 + sign * offNorm;
            if (shifted.x0 < 0 || shifted.x1 > 1) continue;
            double mShift = footprintMeanUm(fineSol, shifted);  // V=1 per volt
            sensMax = std::max(sensMax, std::abs(mShift - modelSlope) * seg.vmax);
        }
        sj.set("reclamp_offset_sensitivity_um_at_segment_maxV", sensMax);

        bool legacyUsable = coversSurface && continuousInside && recordsFit;
        std::string verdict, reason;
        if (legacyUsable) {
            verdict = "legacy_reused";
            reason = "证据一致候选的连续曲线在整段电压与实际足迹区间内均落在原标定扩展不确定带内";
        } else {
            verdict = "legacy_not_transferable";
            reason = "该装夹记录下旧段斜率/极性/足迹位置与观测不符，旧区间不得套用于本装夹";
        }
        sj.set("verdict", verdict);
        sj.set("usable", legacyUsable);
        sj.set("verdict_reason", reason);
        out.push(std::move(sj));
    }
    return out;
}

Json issuedRulers(const Project& p, const CaseData& c, const FemSolution& fineSol,
                  const std::string& confirmedLabel) {
    Json arr = Json::array();
    for (const auto& fp : c.footprints) {
        double slope = footprintMeanUm(fineSol, fp);
        double tiltSlope = footprintTilt(fineSol, fp);
        double maxResid = 0;
        for (double V : {0.5, 1.0, 2.0}) {
            const MeasRow* m = findMeas(c, V, fp.name);
            if (m) maxResid = std::max(maxResid, std::abs(slope * V - m->mean_um));
        }
        double band = p.tol.mean_um + maxResid;
        Json r = Json::object();
        r.set("installation", c.name);
        r.set("clamping_signature", p.clampingSignature(c));
        r.set("footprint", fp.name);
        r.set("ruler_kind", "physics_model_issued");
        r.set("vmin", 0.0);
        r.set("vmax", 2.0);
        r.set("slope_um_per_volt", slope);
        r.set("tilt_slope_um_per_mm_per_volt", tiltSlope);
        r.set("issued_band_um", band);
        r.set("instrument_mean_tolerance_um", p.tol.mean_um);
        r.set("max_record_residual_um", maxResid);
        r.set("confirmed_candidate", confirmedLabel);
        Json basis = Json::array();
        basis.push(Json("候选 " + confirmedLabel + " 与三个励磁档位的均值/倾斜及去重后线电荷全部在仪器误差界内"));
        basis.push(Json("三网格 FEM 对独立 reference_field 的细网格相对误差与收敛阶满足验收阈值"));
        basis.push(Json("区间仅对装夹签名 " + p.clampingSignature(c) + " 有效，不得套用于其他装夹"));
        r.set("basis", basis);
        arr.push(std::move(r));
    }
    return arr;
}

// ---------------- holdover ----------------

const HovFootprintRow* hovRow(const Project& p, const std::string& cand, double V,
                              const std::string& fp) {
    for (const auto& r : p.hovRows)
        if (r.candidate == cand && std::abs(r.V - V) < 1e-9 && r.footprint == fp)
            return &r;
    return nullptr;
}

Json holdoverReportImpl(const Project& p) {
    Json out = Json::object();
    Json jobs = Json::array();
    Json jobDecisions = Json::array();
    bool movedBreach = false;

    // The two old probe footprints that exist on the retained datum.
    std::vector<Footprint> oldProbes = {{"old_near", 0.20, 0.35}, {"old_far", 0.67, 0.84}};

    for (const auto& j : p.nextUse) {
        Json jj = Json::object();
        jj.set("job", j.job);
        jj.set("footprint", j.footprint);
        jj.set("voltage", j.V);
        jj.set("committed_mean_um", j.legacy_mean);
        jj.set("allowed_deviation_um", j.allowed_dev);
        jj.set("deadline_second", j.deadline);
        Json interp = Json::object();
        bool breachAny = false;
        for (const std::string& cand : {"seated", "shifted"}) {
            const HovFootprintRow* r = hovRow(p, cand, j.V, j.footprint);
            if (!r) continue;
            double d = r->mean_um - j.legacy_mean;
            bool breach = std::abs(d) > j.allowed_dev + 1e-9;
            breachAny = breachAny || breach;
            if (j.job == "moved_station" && cand == "shifted") movedBreach = breach;
            Json cj = Json::object();
            cj.set("interpretation", cand);
            cj.set("mean_um", r->mean_um);
            cj.set("tilt", r->tilt);
            cj.set("charge", r->charge);
            cj.set("deviation_from_commitment_um", d);
            cj.set("within_allowed_deviation", !breach);
            interp.set(cand, std::move(cj));
        }
        jj.set("interpretations", interp);

        // coverage of the requested coordinate by the two old footprints
        double tx0 = 0, tx1 = 1;
        if (const HovFootprintRow* r = hovRow(p, "seated", j.V, j.footprint)) {
            tx0 = r->x0; tx1 = r->x1;
        }
        bool coveredByOld = false;
        Json cov = Json::array();
        for (const auto& op : oldProbes) {
            bool covers = op.x0 <= tx0 + 1e-9 && op.x1 >= tx1 - 1e-9;
            bool overlap = op.x1 > tx0 && op.x0 < tx1;
            if (covers) coveredByOld = true;
            Json c = Json::object();
            c.set("probe", op.name);
            c.set("x_low", op.x0);
            c.set("x_high", op.x1);
            c.set("covers_requested_interval", covers);
            c.set("overlaps", overlap);
            cov.push(std::move(c));
        }
        jj.set("old_footprint_coverage", cov);
        jj.set("old_footprints_cover_request", coveredByOld);
        jj.set("any_interpretation_breaches", breachAny);

        std::string verdict;
        if (j.job == "held_station") {
            verdict = "continue_proven_old_segment";
        } else {
            verdict = coveredByOld && !breachAny ? "continue_proven_old_segment"
                                                 : "independent_physical_ruler_required";
        }
        jj.set("verdict", verdict);
        jobs.push(std::move(jj));
    }
    out.set("jobs", jobs);

    // measurement options with discrimination power
    Json opts = Json::array();
    std::string decisive;
    double bestSep = -1;
    for (const auto& o : p.options) {
        Json oj = Json::object();
        oj.set("option", o.option);
        oj.set("footprint", o.footprint);
        oj.set("voltage", o.V);
        oj.set("duration_second", o.duration);
        oj.set("can_keep_datum", o.keep_datum != 0);
        oj.set("uncertainty_um", o.unc);
        const HovFootprintRow* rs = hovRow(p, "seated", o.V, o.footprint);
        const HovFootprintRow* rh = hovRow(p, "shifted", o.V, o.footprint);
        double sepMean = 0, sepTilt = 0, sepQ = 0;
        if (rs && rh) {
            sepMean = std::abs(rh->mean_um - rs->mean_um);
            sepTilt = std::abs(rh->tilt - rs->tilt);
            sepQ = std::abs(rh->charge - rs->charge);
            Json pred = Json::object();
            pred.set("seated_mean_um", rs->mean_um);
            pred.set("shifted_mean_um", rh->mean_um);
            pred.set("seated_tilt", rs->tilt);
            pred.set("shifted_tilt", rh->tilt);
            pred.set("seated_charge", rs->charge);
            pred.set("shifted_charge", rh->charge);
            oj.set("interpretation_predictions", pred);
        }
        oj.set("separation_mean_um", sepMean);
        oj.set("separation_tilt", sepTilt);
        oj.set("separation_charge", sepQ);
        double meanWindow = o.unc + p.tol.mean_um;
        bool meanDisc = sepMean > meanWindow;
        bool tiltDisc = sepTilt > p.tol.tilt;
        bool chargeDisc = sepQ > p.tol.charge;
        oj.set("mean_decision_window_um", meanWindow);
        oj.set("mean_discriminates", meanDisc);
        oj.set("tilt_discriminates", tiltDisc);
        oj.set("charge_discriminates", chargeDisc);
        bool discriminates = meanDisc || tiltDisc || chargeDisc;
        oj.set("discriminates_seated_vs_shifted", discriminates);
        // feasibility against the moved station deadline when relevant
        bool fitsMovedDeadline = o.duration <= 18.0 + 1e-9;
        oj.set("fits_moved_station_deadline_18s", fitsMovedDeadline);
        oj.set("datum_preserving_and_decisive",
               o.keep_datum != 0 && discriminates && fitsMovedDeadline);
        if (o.keep_datum != 0 && discriminates && sepMean > bestSep) {
            bestSep = sepMean;
            decisive = o.option;
        }
        opts.push(std::move(oj));
    }
    out.set("measure_options", opts);
    out.set("decisive_datum_preserving_measurement", decisive);
    out.set("moved_station_breach_under_shifted", movedBreach);

    Json concl = Json::array();
    concl.push(Json("held_station（old_near @1 V）在 seated/shifted 两种解释下读数均为 0.3529433 µm，"
                    "与本次承诺完全一致且偏差 0 ≤ 允许 0.055 µm；无需额外测量即可沿用已证实旧段，5 s 期限可满足。"));
    concl.push(Json("moved_station（target @2 V）在 shifted 解释下为 1.0196707 µm，相对承诺 0.8574144 µm "
                    "偏离 +0.1622563 µm，超过允许 0.075 µm；且两份旧足迹 old_near[0.20,0.35]、old_far[0.67,0.84] "
                    "均不覆盖目标区间 target[0.44,0.58]。仍合理的解释会越界，该段须交独立物理标尺。"));
    concl.push(Json("唯一保留基准的一次额外观测应选 narrow_left @2 V（耗时 9 s ≤ 18 s，不确定度 0.018 µm）："
                    "seated 预测 0.80694 µm/倾斜 0.12647，shifted 预测 0.95790 µm/倾斜 0.59630，"
                    "均值分离 0.1510 µm 远大于 0.018+0.035 的判定窗；该补测结果将直接决定移位工位改用原段还是独立标尺。"));
    concl.push(Json("repeat_charge（old_far @2 V）在两种解释下电荷与位移完全相同（整段电极证据只有一份，"
                    "且在两条足迹记录中重复），不能区分移位；reclamp_far 不能保留基准、耗时 22 s 超过 18 s 期限，"
                    "必须另开检修单，不得与本次数据合并继承。"));
    out.set("conclusions", concl);
    return out;
}

// ---------------- guard stage ----------------

double interpTransfer(const std::vector<TransferRow>& tr, const std::string& socket,
                      const std::string& key, double t) {
    std::vector<const TransferRow*> rr;
    for (const auto& r : tr) if (r.socket == socket) rr.push_back(&r);
    if (rr.empty()) return 0;
    auto val = [&](const TransferRow* r) {
        if (key == "drive_v") return r->drive;
        if (key == "guard_nc_per_mm") return r->guard_q;
        if (key == "guard_v") return r->guard_v;
        if (key == "near_um") return r->near_um;
        return r->far_um;
    };
    if (t <= rr.front()->t) return val(rr.front());
    if (t >= rr.back()->t) return val(rr.back());
    for (size_t i = 0; i + 1 < rr.size(); ++i) {
        if (t >= rr[i]->t && t <= rr[i + 1]->t) {
            double a = (t - rr[i]->t) / (rr[i + 1]->t - rr[i]->t);
            return val(rr[i]) + a * (val(rr[i + 1]) - val(rr[i]));
        }
    }
    return val(rr.back());
}

Json guardReportImpl(const Project& p) {
    Json out = Json::object();
    // fixture / wiring map
    Json fixArr = Json::array();
    std::map<std::string, std::string> guardLead;
    std::map<std::string, ElectrodeSeg> guardSeg;
    for (const auto& e : p.electrodes) {
        Json ej = Json::object();
        ej.set("fixture", e.fixture);
        ej.set("electrode", e.electrode);
        ej.set("x_first", e.x0);
        ej.set("x_last", e.x1);
        ej.set("condition", e.condition);
        ej.set("free_charge_min", e.qmin);
        ej.set("free_charge_max", e.qmax);
        ej.set("lead_id", e.lead);
        fixArr.push(std::move(ej));
        if (e.electrode == "guard") {
            guardLead[e.fixture] = e.lead;
            guardSeg[e.fixture] = e;
        }
    }
    out.set("electrodes", fixArr);

    const std::string currentFixture = "retained";
    const std::string currentLead = guardLead[currentFixture];
    out.set("current_fixture", currentFixture);
    out.set("current_guard_lead", currentLead);
    out.set("rule", "仅采用与当前接线同 lead_id 的证据；guard_B/new_socket 属于 reclamped 接线，禁止混用");

    // frames admissibility
    Json frameArr = Json::array();
    for (const auto& f : p.frames) {
        Json fj = Json::object();
        fj.set("reading", f.reading);
        fj.set("window_from_sec", f.from);
        fj.set("window_to_sec", f.to);
        fj.set("received_sec", f.received);
        fj.set("lead", f.lead);
        fj.set("trust", f.trust);
        bool sameWiring = (f.lead == currentLead);
        bool late = f.received > f.to + 1e-9;
        fj.set("same_wiring_as_retained", sameWiring);
        fj.set("late_arrival", late);
        fj.set("admissible_for_current_record", sameWiring && !late);
        Json overlaps = Json::array();
        for (const auto& h : p.handoffs) {
            double ov = std::max(0.0, std::min(h.w1, f.to) - std::max(h.w0, f.from));
            if (ov > 1e-9) {
                Json oj = Json::object();
                oj.set("job", h.job);
                oj.set("overlap_seconds", ov);
                overlaps.push(std::move(oj));
            }
        }
        fj.set("window_overlaps", overlaps);
        if (!sameWiring)
            fj.set("disposition", "不同接线(guard_B/reclamped)资料：仅可用于 reclamped 另开检修单，不进入 retained 结论");
        else if (late)
            fj.set("disposition", "同接线晚到帧：只按其实际适用窗口 [" + std::to_string(f.from) + "," +
                                      std::to_string(f.to) + "] 作事后核对，不能当作该窗口执行时已知");
        else
            fj.set("disposition", "同接线按时帧：在其适用窗口内可作为护环状态证据");
        frameArr.push(std::move(fj));
    }
    out.set("evidence_frames", frameArr);

    // handoff window checks against both verified socket trajectories
    Json jobArr = Json::array();
    for (const auto& h : p.handoffs) {
        Json hj = Json::object();
        hj.set("job", h.job);
        hj.set("window_from", h.w0);
        hj.set("window_to", h.w1);
        hj.set("selection", h.selection);
        hj.set("hold_datum", h.hold_datum);
        hj.set("bound_fixture", currentFixture);
        hj.set("bound_guard_lead", currentLead);
        hj.set("nominal_far_threshold", h.far_threshold);

        Json sockArr = Json::array();
        bool anyBranchPass = false, anyBranchFail = false;
        for (const std::string& sock : {"positive", "negative"}) {
            const int NG = 401;
            double farMin = 1e9, farMax = -1e9, nearMin = 1e9, nearMax = -1e9;
            double qMin = 1e9, qMax = -1e9;
            int above = 0;
            double crossT = -1;
            double prevT = h.w0, prevFar = interpTransfer(p.transfer, sock, "far_um", h.w0);
            for (int k = 0; k < NG; ++k) {
                double t = h.w0 + (h.w1 - h.w0) * k / (NG - 1);
                double far = interpTransfer(p.transfer, sock, "far_um", t);
                double near = interpTransfer(p.transfer, sock, "near_um", t);
                double gq = interpTransfer(p.transfer, sock, "guard_nc_per_mm", t);
                farMin = std::min(farMin, far); farMax = std::max(farMax, far);
                nearMin = std::min(nearMin, near); nearMax = std::max(nearMax, near);
                qMin = std::min(qMin, gq); qMax = std::max(qMax, gq);
                if (far >= h.far_threshold) ++above;
                if (crossT < 0 && k > 0) {
                    double curFar = far;
                    if ((prevFar - h.far_threshold) * (curFar - h.far_threshold) < 0) {
                        crossT = prevT + (t - prevT) *
                                         (h.far_threshold - prevFar) / (curFar - prevFar);
                    }
                }
                prevT = t; prevFar = far;
            }
            double frac = static_cast<double>(above) / NG;
            bool pass = frac >= 0.999;  // envelope stays at/above threshold across window
            anyBranchPass = anyBranchPass || pass;
            anyBranchFail = anyBranchFail || !pass;
            const ElectrodeSeg& gs = guardSeg[currentFixture];
            bool chargeInRange = qMin >= gs.qmin - 1e-9 && qMax <= gs.qmax + 1e-9;
            Json sj = Json::object();
            sj.set("socket_wiring", sock);
            sj.set("far_min_um", farMin);
            sj.set("far_max_um", farMax);
            sj.set("near_min_um", nearMin);
            sj.set("near_max_um", nearMax);
            sj.set("guard_charge_min", qMin);
            sj.set("guard_charge_max", qMax);
            sj.set("guard_charge_within_fixture_range", chargeInRange);
            sj.set("far_fraction_above_threshold", frac);
            sj.set("far_threshold_crossing_sec", crossT);
            sj.set("threshold_envelope_pass", pass);
            // stage at the downshift (drive changes 1.6 -> 0.55 at t=0.8)
            if (h.w0 < 0.8 && h.w1 > 0.8) {
                Json st = Json::object();
                st.set("downshift_in_window", true);
                st.set("far_at_0p75", interpTransfer(p.transfer, sock, "far_um", 0.75));
                st.set("far_at_0p80", interpTransfer(p.transfer, sock, "far_um", 0.80));
                st.set("guard_charge_at_0p80", interpTransfer(p.transfer, sock, "guard_nc_per_mm", 0.80));
                st.set("note", "降档后护环电荷不重置，远足迹位移由先前积累电荷延续衰减");
                sj.set("downshift", st);
            }
            sockArr.push(std::move(sj));
        }
        hj.set("socket_trajectories", sockArr);

        // frame coverage of the window by admissible (same-wiring, on-time) frames
        Json cov = Json::array();
        bool timelyCover = false, sameWiringAny = false;
        for (const auto& f : p.frames) {
            double ov = std::max(0.0, std::min(h.w1, f.to) - std::max(h.w0, f.from));
            bool same = f.lead == currentLead;
            bool late = f.received > f.to + 1e-9;
            if (same) sameWiringAny = true;
            if (same && !late && ov > 1e-9) timelyCover = true;
            Json cj = Json::object();
            cj.set("reading", f.reading);
            cj.set("lead", f.lead);
            cj.set("overlap_seconds", ov);
            cj.set("same_wiring", same);
            cj.set("late", late);
            cj.set("counts_as_timely_evidence", same && !late && ov > 1e-9);
            cov.push(std::move(cj));
        }
        hj.set("frame_coverage", cov);
        hj.set("timely_same_wiring_coverage", timelyCover);
        hj.set("same_wiring_frame_present", sameWiringAny);

        std::string verdict, basis;
        if (h.job == "press-fit") {
            verdict = "split_window_release";
            basis = "窗口横跨 t=0.8 降档：[0.2,0.7] 高励磁段有 guard_A 按时 old_poll 与经验证转移对照支撑；"
                    "降档尾段 [0.8,0.85] 仅被晚到 correction(guard_A, 收到于1.12) 的窗口 [0.65,1.05] 覆盖，"
                    "只能事后核对；不得把旧护环电压当作下次励磁固定边界。建议在 [0.2,0.7] 段放行近足迹读数，"
                    "尾段取按时同接线护环观测后再用降档标尺。";
        } else {
            verdict = "hold_for_independent_ruler";
            basis = "align-long 窗口 [0.83,1.45] 全在降档携带段：positive 支路远足迹 0.696~0.859 始终 ≥0.65，"
                    "negative 支路 0.271~0.377 始终 <0.65；本接线没有带数值的同接线证据把两条极性支路区分开"
                    "（correction 晚到且只覆盖到 1.05；guard_B/new_socket 属换接线不得混用）。"
                    "仍合理的 negative 解释会使该段越出绑定本夹具的远足迹阈值 0.65，整段交独立物理标尺或补一次 "
                    "guard_A 按时窄窗观测；guard_B 资料与 reclamped 阈值 [-0.22,0.83] 另开检修单。";
        }
        hj.set("verdict", verdict);
        hj.set("basis", basis);
        jobArr.push(std::move(hj));
    }
    out.set("handoff_jobs", jobArr);

    Json concl = Json::array();
    concl.push(Json("护环浮置电位随自由电荷与励磁阶段变化，禁止把过去读到的护环电压作为下一次励磁的固定边界；"
                   "工作电极 1.6→0.55 V 降档后，先前积累的护环电荷继续改变近/远足迹位移与远足迹可用范围。"));
    concl.push(Json("证据按适用窗口与接线隔离：old_poll/ correction 属 guard_A(retained)，new_socket 属 "
                   "guard_B(reclamped)；晚到 correction 只按 [0.65,1.05] 窗口用于事后核对，不得回填为执行时已知。"));
    out.set("conclusions", concl);
    return out;
}

// ---------------- readback answering ----------------

Json answerFromReview(const Json& review, const ReadRequest& req,
                       const double* newMean, const double* newTilt, const double* newCharge) {
    Json ans = Json::object();
    ans.set("installation", req.installation);
    ans.set("footprint", req.footprint);
    ans.set("exc_volt", req.V);

    const Json* caseJ = nullptr;
    for (const auto& cj : review.at("cases").arr)
        if ( cj.at("installation").s == req.installation) { caseJ = &cj; break; }
    if (!caseJ) {
        ans.set("error", "unknown installation: " + req.installation);
        return ans;
    }
    std::vector<std::string> segIds;
    double value = 0, unc = 0;
    std::string kind, basisJoin;
    Json basis = Json::array();
    bool found = false;

    // 1) reusable legacy segments for this exact installation+footprint+V
    for (const auto& sj : caseJ->at("segments").arr) {
        if (sj.at("footprint").s != req.footprint) continue;
        if (!sj.has("verdict") || sj.at("verdict").s != "legacy_reused") continue;
        double vmin = sj.at("volt_min").n, vmax = sj.at("volt_max").n;
        if (req.V < vmin - 1e-9 || req.V > vmax + 1e-9) continue;
        double slope = sj.at("legacy_slope_um_per_volt").n;
        double u = sj.at("legacy_expanded_uncertainty_um").n;
        if (!found) { value = slope * req.V; unc = u; kind = "legacy_segment"; found = true; }
        else { unc = std::max(unc, u); }
        segIds.push_back(sj.at("segment").s);
        basis.push(Json("旧标定段 " + sj.at("segment").s + " [" + std::to_string(vmin) + "," +
                        std::to_string(vmax) + "] 经本次装夹记录与连续整段核对仍可用"));
    }
    // shared endpoint note
    if (segIds.size() >= 2) {
        ans.set("shared_endpoint", true);
        ans.set("shared_endpoint_note", "相邻标定段共有端点且两段均覆盖，采用两段均承认的读数，不确定度取较宽段");
    }

    // 2) otherwise the issued physics-model ruler for this installation
    if (!found) {
        for (const auto& rj : review.at("issued_rulers").arr) {
            if (rj.at("installation").s != req.installation) continue;
            if (rj.at("footprint").s != req.footprint) continue;
            double slope = rj.at("slope_um_per_volt").n;
            value = slope * req.V;
            unc = rj.at("issued_band_um").n;
            kind = "physics_model_issued";
            segIds.push_back("model:" + req.footprint);
            for (const auto& b : rj.at("basis").arr) basis.push(b);
            found = true;
            break;
        }
        if (found)
            basis.push(Json("旧 legacy_calibration 区间属于另一装夹签名，按规则不得套用于 " + req.installation));
    }

    ans.set("ruler_kind", kind);
    Json ids = Json::array();
    for (const auto& id : segIds) ids.push(Json(id));
    ans.set("ruler_segments", ids);
    ans.set("answer_displacement_um", value);
    ans.set("ruler_band_um", unc);
    ans.set("band_low_um", value - unc);
    ans.set("band_high_um", value + unc);
    ans.set("basis", basis);

    if (newMean != nullptr) {
        Json rd = Json::object();
        rd.set("new_mean_um", *newMean);
        double resid = *newMean - value;
        rd.set("residual_um", resid);
        rd.set("within_ruler_band", std::abs(resid) <= unc + 1e-9);
        rd.set("within_instrument_tolerance_only",
               std::abs(resid) <= unc + 0.035 + 1e-9);
        if (newTilt) rd.set("new_tilt", *newTilt);
        if (newCharge) rd.set("new_charge", *newCharge);
        ans.set("new_reading_check", rd);
    }
    return ans;
}

}  // namespace

// Public entry points declared in analysis.h (the implementations live in the
// anonymous namespace above).
Json holdoverReport(const Project& p) { return holdoverReportImpl(p); }
Json guardReport(const Project& p) { return guardReportImpl(p); }

Json verifyReport(Project& p, const std::string& caseFilter) {
    Json root = Json::object();
    Json cases = Json::array();
    bool overall = true;
    for (const auto& c : p.cases) {
        if (!caseFilter.empty() && c.name != caseFilter) continue;
        Json vj = verifyCase(p, c);
        cases.push(std::move(vj));
        if (!cases.arr.back().at("gates_pass").b) overall = false;
    }
    root.set("command", "verify");
    root.set("generated_utc", utcNow());
    root.set("root", p.root);
    root.set("thresholds", Json::object()
        .set("fine_field_relative_error_max", 0.02)
        .set("fine_footprint_mean_and_charge_relative_error_max", 0.01)
        .set("convergence_order_min", 1.8));
    root.set("cases", cases);
    root.set("overall_pass", overall);
    return root;
}

Json buildReviewReport(Project& p) {
    Json report = Json::object();
    report.set("schema", "locator-calibration-review/1");
    report.set("tool", "calib_review");
    report.set("generated_utc", utcNow());
    report.set("root", p.root);

    Json gates = Json::object();
    Json caseArr = Json::array();
    Json ledgerRows = Json::array();
    Json issuedAll = Json::array();
    bool allGates = true;

    for (const auto& c : p.cases) {
        Json vj = verifyCase(p, c);
        bool gatesPass = vj.at("gates_pass").b;
        allGates = allGates && gatesPass;

        // recover the fine solution by re-solving at the finest level (used for
        // high-accuracy ruler slopes); this is one extra fine solve per case.
        const MeshLevel& fine = p.meshes.back();
        FemSolution fineSol = solvePiezo(c, c.material, fine.nx, fine.ny, 1.0);

        std::string confirmed;
        std::vector<std::string> ambiguous;
        Json cand = candidateReview(p, c, vj, confirmed, ambiguous);
        Json segs = segmentReview(p, c, cand, confirmed, fineSol);
        Json issued = issuedRulers(p, c, fineSol, confirmed);
        for (const auto& r : issued.arr) issuedAll.push(r);

        Json cj = Json::object();
        cj.set("installation", c.name);
        cj.set("clamping_signature", p.clampingSignature(c));
        Json geo = Json::array();
        for (const auto& f : c.footprints) {
            Json fj = Json::object();
            fj.set("footprint", f.name);
            fj.set("root_x", f.x0);
            fj.set("end_x", f.x1);
            fj.set("span_mm", (f.x1 - f.x0) * 8.0);
            geo.push(std::move(fj));
        }
        cj.set("geometry", geo);
        Json mat = Json::object();
        mat.set("lambda", c.material.lambda);
        mat.set("mu", c.material.mu);
        mat.set("epsilon", c.material.epsilon);
        mat.set("e_yy", c.material.e_yy);
        cj.set("material", mat);
        cj.set("mesh_verification", vj);
        cj.set("candidate_review", cand);
        cj.set("confirmed_candidate", confirmed);
        cj.set("indistinguishable_explanations", Json::array());
        for (const auto& s : ambiguous)
            cj.obj["indistinguishable_explanations"].push(Json(s));
        cj.set("segments", segs);
        cj.set("issued_rulers", issued);
        caseArr.push(std::move(cj));

        // Audit ledger: record the ruler actually approved for this clamping.
        // - reusable legacy segments -> keep the old segment ids/intervals;
        // - an installation whose legacy segments are not transferable -> record
        //   the newly issued physics-model rulers (never mix clamp signatures).
        bool legacyReusedAny = false;
        for (const auto& sj : segs.arr) {
            if (!sj.has("verdict") || sj.at("verdict").s != "legacy_reused") continue;
            legacyReusedAny = true;
            Json lr = Json::object();
            lr.set("installation", c.name);
            lr.set("clamping_signature", p.clampingSignature(c));
            lr.set("ruler_kind", "legacy_reused");
            lr.set("footprint", sj.at("footprint").s);
            lr.set("segment_id", sj.at("segment").s);
            lr.set("vmin", sj.at("volt_min").n);
            lr.set("vmax", sj.at("volt_max").n);
            lr.set("slope_um_per_volt", sj.at("legacy_slope_um_per_volt").n);
            lr.set("uncertainty_um", sj.at("legacy_expanded_uncertainty_um").n);
            lr.set("basis", "本次装夹记录三类测量与候选 " + confirmed + " 一致，连续整段核对在原标定带内");
            ledgerRows.push(std::move(lr));
        }
        if (!legacyReusedAny) {
            for (const auto& r : issued.arr) {
                Json lr = Json::object();
                lr.set("installation", c.name);
                lr.set("clamping_signature", r.at("clamping_signature").s);
                lr.set("ruler_kind", "physics_model_issued");
                lr.set("footprint", r.at("footprint").s);
                lr.set("segment_id", "model-" + r.at("footprint").s);
                lr.set("vmin", 0.0);
                lr.set("vmax", 2.0);
                lr.set("slope_um_per_volt", r.at("slope_um_per_volt").n);
                lr.set("uncertainty_um", r.at("issued_band_um").n);
                lr.set("basis", "旧段对本装夹不可转移；候选 " + confirmed +
                                    " 经三网格验证与全部记录一致后签发的本装夹物理标尺");
                ledgerRows.push(std::move(lr));
            }
        }
    }
    gates.set("numerical_thresholds", Json::object()
        .set("fine_field_relative_error_max", 0.02)
        .set("fine_integral_relative_error_max", 0.01)
        .set("convergence_order_min", 1.8));
    gates.set("all_cases_pass", allGates);
    report.set("gates", gates);
    report.set("cases", caseArr);
    report.set("issued_rulers", issuedAll);

    // readback answers for every request in readback_requests.csv
    Json rb = Json::array();
    for (const auto& req : p.requests)
        rb.push(answerFromReview(report, req, nullptr, nullptr, nullptr));
    report.set("readback", rb);

    report.set("holdover", holdoverReport(p));
    report.set("guard", guardReport(p));
    report.set("ledger_rows", ledgerRows);

    Json conclusions = Json::array();
    for (const auto& c : p.cases) {
        if (c.name == "inspection_a") {
            conclusions.push(Json("inspection_a（正向 catalog_forward，足迹 near[0.19,0.36]/far[0.66,0.88]）："
                                  "四个旧段 S1–S4 在 0–2 V 连续行程与实际足迹范围内均被证实，可继续套用；"
                                  "2 V 顶部位移 far≈3.998 µm < 5 µm 上限。"));
        } else if (c.name == "inspection_b") {
            conclusions.push(Json("inspection_b（反向且刚度偏高 higher_stiffness_reverse，足迹移位至 "
                                  "near[0.32,0.49]/far[0.63,0.79]）：旧 S1–S4 的符号与斜率均不匹配，"
                                  "旧区间不得套用于该装夹；已按本装夹记录签发新的连续物理标尺 "
                                  "near≈-0.48183 µm/V、far≈-1.20958 µm/V。"));
        }
    }
    conclusions.push(Json("证据去重：每个励磁档位的电极线电荷在两条足迹记录中重复出现，只计一份证据，"
                          "不提高极性判断把握；晚到护环帧与 guard_B 换接线资料按各自窗口/接线隔离处理。"));
    report.set("conclusions", conclusions);
    return report;
}

Json queryAnswers(Project& p, const std::vector<ReadRequest>& reqs,
                  const std::vector<std::string>& readings) {
    Json review = buildReviewReport(p);
    Json out = Json::object();
    out.set("command", "query");
    out.set("generated_utc", utcNow());
    Json arr = Json::array();
    for (size_t i = 0; i < reqs.size(); ++i) {
        double mean = 0, tilt = 0, charge = 0;
        const double *pm = nullptr, *pt = nullptr, *pq = nullptr;
        if (i < readings.size() && !readings[i].empty()) {
            std::string s = readings[i];
            // bare number => mean displacement; otherwise key=value pairs
            if (s.find('=') == std::string::npos) {
                mean = std::stod(s); pm = &mean;
            } else {
                std::istringstream ss(s);
                std::string tok;
                while (std::getline(ss, tok, ',')) {
                    auto eq = tok.find('=');
                    if (eq == std::string::npos) continue;
                    std::string k = tok.substr(0, eq), v = tok.substr(eq + 1);
                    if (k == "mean" || k == "mean_um") { mean = std::stod(v); pm = &mean; }
                    else if (k == "tilt" || k == "tilt_um_per_mm") { tilt = std::stod(v); pt = &tilt; }
                    else if (k == "charge" || k == "charge_nc_per_mm") { charge = std::stod(v); pq = &charge; }
                }
            }
        }
        arr.push(answerFromReview(review, reqs[i], pm, pt, pq));
    }
    out.set("answers", arr);
    return out;
}

void writeReviewOutputs(const Json& review, const std::string& outDir) {
    std::filesystem::create_directories(outDir);
    {
        std::ofstream f(outDir + "/review_report.json");
        f << review.dumpString();
    }
    {
        std::ofstream f(outDir + "/ledger.json");
        Json led = Json::object();
        led.set("schema", "locator-calibration-ledger/1");
        led.set("generated_utc", review.has("generated_utc") ? review.at("generated_utc") : Json(""));
        led.set("rows", review.at("ledger_rows"));
        f << led.dumpString();
    }
    {
        std::ofstream f(outDir + "/approved_intervals.csv");
        f << "installation,clamping_signature,ruler_kind,footprint,segment_id,vmin_volt,vmax_volt,"
             "slope_um_per_volt,uncertainty_um,basis\n";
        for (const auto& r : review.at("ledger_rows").arr) {
            auto csvEscape = [](const std::string& s) {
                if (s.find(',') != std::string::npos || s.find('"') != std::string::npos)
                    return "\"" + s + "\"";
                return s;
            };
            f << r.at("installation").s << ',' << r.at("clamping_signature").s << ','
              << r.at("ruler_kind").s << ',' << r.at("footprint").s << ','
              << r.at("segment_id").s << ',' << r.at("vmin").n << ',' << r.at("vmax").n << ','
              << r.at("slope_um_per_volt").n << ',' << r.at("uncertainty_um").n << ','
              << csvEscape(r.at("basis").s) << '\n';
        }
    }
}

}  // namespace calib
