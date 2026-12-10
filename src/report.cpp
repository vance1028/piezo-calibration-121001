#include "analysis.h"
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>

namespace calib {

using namespace std;

namespace {

std::string fmt(double v, int prec = 4) {
    if (std::isnan(v)) return "-";
    std::ostringstream os;
    os << std::fixed << std::setprecision(prec) << v;
    return os.str();
}
std::string fmt6(double v) { return fmt(v, 6); }

void line(std::ostringstream& os, const std::string& s = "") { os << s << '\n'; }

void renderVerify(std::ostringstream& os, const Json& rep) {
    line(os, "==============================================================");
    line(os, " 三网格有限元核验（独立 reference_field 对照）");
    line(os, "==============================================================");
    for (const Json& c : rep.at("cases").arr) {
        line(os, "\n[装夹记录] " + c.at("installation").s +
                     "  签名 " + c.at("clamping_signature").s);
        for (const Json& lv : c.at("levels").arr) {
            os << "  网格 L" << lv.at("level").n << " (" << (int)lv.at("nx").n << "x"
               << (int)lv.at("ny").n << ")  自含带状 LU 直接求解, 残差 "
               << scientific << std::setprecision(2)
               << lv.at("solver_residual").n << defaultfloat << '\n';
            for (const Json& f : lv.at("fields").arr) {
                os << "    场 " << std::left << std::setw(10) << f.at("field").s
                   << " RMSE=" << fixed << setprecision(6) << f.at("rmse_norm").n
                   << "  相对L2=" << setprecision(4) << f.at("relative_l2").n;
                if (f.has("relative_l2_scaled_by_displacement"))
                    os << "  (零参考,按位移尺度=" << setprecision(4)
                       << f.at("relative_l2_scaled_by_displacement").n << ")";
                os << '\n';
            }
            for (const Json& fc : lv.at("footprint_checks").arr) {
                os << "    足迹 " << std::left << std::setw(5) << fc.at("footprint").s
                   << " 均值 pred=" << setprecision(6) << fc.at("mean_pred_um").n
                   << " obs=" << fc.at("mean_obs_um").n
                   << " 相对偏差=" << setprecision(3) << 100.0 * fc.at("mean_relative_error").n
                   << "%  倾斜绝对偏差=" << setprecision(5) << fc.at("tilt_abs_error").n << '\n';
            }
            os << "    线电荷 pred=" << setprecision(6) << lv.at("charge_pred_nc_per_mm").n
               << " obs=" << lv.at("charge_obs_nc_per_mm").n
               << " 相对偏差=" << setprecision(3) << 100.0 * lv.at("charge_relative_error").n
               << "%\n";
            if (lv.has("convergence_from_previous")) {
                const Json& co = lv.at("convergence_from_previous");
                os << "    相邻网格阶(RMSE): ux=" << setprecision(3) << co.at("ux_order_rmse").n
                   << " uy=" << co.at("uy_order_rmse").n
                   << " phi=" << co.at("potential_order_rmse").n
                   << " 最小=" << co.at("min_order_rmse").n << '\n';
            }
        }
        if (c.has("convergence_summary")) {
            const Json& cs = c.at("convergence_summary");
            os << "  三网格拟合收敛阶(RMSE, 阈值1.8):\n";
            for (const Json& f : cs.at("fields").arr) {
                os << "    " << std::left << setw(10) << f.at("field").s
                   << " 拟合阶=" << fixed << setprecision(3) << f.at("order_fit_rmse").n
                   << " (MSE阶=" << f.at("order_fit_mse").n
                   << ", 细网格对=" << f.at("order_fine_pair_rmse").n << ") "
                   << (f.at("pass").b ? "PASS" : "FAIL") << '\n';
            }
            os << "  收敛阶总判定: " << (cs.at("pass").b ? "PASS" : "FAIL")
               << " (最小拟合阶 " << cs.at("min_order_fit_rmse").n << ")\n";
        }
        const Json& g = c.at("gate_detail");
        os << "  验收门槛: 细网格场误差<=2%: "
           << (g.at("fine_field_errors_pass").b ? "通过" : "失败")
           << "; 细网格足迹均值/电荷<=1%: "
           << (g.at("fine_integrals_pass_1pct").b ? "通过" : "失败")
           << "; 本记录总判定: " << (c.at("gates_pass").b ? "全部通过" : "存在未达标项") << '\n';
    }
    line(os, "\n总体数值门槛: " + std::string(rep.at("overall_pass").b ? "PASS" : "FAIL"));
}

void renderCaseReview(std::ostringstream& os, const Json& c) {
    line(os, "\n--------------------------------------------------------------");
    line(os, "[复核] 装夹 " + c.at("installation").s +
                 "  签名 " + c.at("clamping_signature").s);
    os << "  材料 lambda=" << c.at("material").at("lambda").n << " mu="
       << c.at("material").at("mu").n << " epsilon=" << c.at("material").at("epsilon").n
       << " e_yy=" << c.at("material").at("e_yy").n << '\n';
    for (const Json& g : c.at("geometry").arr)
        os << "  实际足迹 " << std::left << std::setw(5) << g.at("footprint").s
           << " x[" << fmt(g.at("root_x").n, 3) << "," << fmt(g.at("end_x").n, 3)
           << "]  跨度 " << fmt(g.at("span_mm").n, 3) << " mm\n";

    const Json& cr = c.at("candidate_review");
    line(os, "  候选解释与三类测量偏差（容差为仪器绝对误差界，非实际偏差）:");
    for (const Json& cand : cr.at("candidates").arr) {
        os << "   * " << std::left << std::setw(24) << cand.at("label").s
           << (cand.at("consistent_with_all_measurements").b ? " [全部观测在界内]"
                                                            : " [存在越界]")
           << "  最大|dMean|=" << fixed << setprecision(4)
           << cand.at("max_abs_deviation_mean_um").n
           << "  最大|dTilt|=" << cand.at("max_abs_deviation_tilt").n
           << "  最大|dQ|=" << cand.at("max_abs_deviation_charge").n << '\n';
        // compact per-voltage detail
        for (const Json& r : cand.at("records").arr) {
            if (r.at("footprint").s.empty() || r.at("measurement").s == "charge_nc_per_mm") {
                if (r.at("measurement").s != "charge_nc_per_mm") continue;
                os << "        V=" << setprecision(1) << r.at("voltage").n
                   << " 电荷(整段唯一证据) d=" << setprecision(5) << showpos
                   << r.at("deviation").n << noshowpos
                   << (r.at("within_tolerance").b ? " ok" : " OUT") << '\n';
            }
        }
        for (const Json& r : cand.at("records").arr) {
            if (r.at("measurement").s != "mean_um") continue;
            os << "        V=" << setprecision(1) << r.at("voltage").n
               << " " << std::left << setw(4) << r.at("footprint").s
               << " dMean=" << setprecision(5) << showpos << r.at("deviation").n << noshowpos
               << (r.at("within_tolerance").b ? " ok" : " OUT")
               << "   ";
            // paired tilt record for same V/fp
            for (const Json& t : cand.at("records").arr) {
                if (t.at("measurement").s == "tilt_um_per_mm" &&
                    t.at("voltage").n == r.at("voltage").n &&
                    t.at("footprint").s == r.at("footprint").s) {
                    os << "dTilt=" << setprecision(5) << showpos << t.at("deviation").n << noshowpos
                       << (t.at("within_tolerance").b ? " ok" : " OUT");
                    break;
                }
            }
            os << '\n';
        }
    }
    line(os, "  可区分结论: 证实候选 = " + c.at("confirmed_candidate").s +
                 (c.at("indistinguishable_explanations").arr.size() > 1
                      ? "；仍不能区分: 见 JSON"
                      : "；其余候选被三类测量联合排除"));

    line(os, "  分段旧标定连续行程核对:");
    for (const Json& s : c.at("segments").arr) {
        os << "   - " << std::left << setw(3) << s.at("segment").s << " "
           << setw(4) << s.at("footprint").s
           << " [" << setprecision(2) << s.at("volt_min").n << "," << s.at("volt_max").n
           << "]V 旧斜率=" << setprecision(3) << s.at("legacy_slope_um_per_volt").n
           << " U=" << s.at("legacy_expanded_uncertainty_um").n
           << " 模型斜率=" << setprecision(5) << s.at("confirmed_model_slope_um_per_volt").n
           << " 最大带外残差=" << setprecision(5) << s.at("max_band_violation_um").n
           << " 重夹偏移敏感度=" << setprecision(4)
           << s.at("reclamp_offset_sensitivity_um_at_segment_maxV").n << '\n';
        os << "       判定: " << s.at("verdict").s << " — " << s.at("verdict_reason").s << '\n';
    }
}

void renderHoldover(std::ostringstream& os, const Json& h) {
    line(os, "\n==============================================================");
    line(os, " 保留基准(holdover)：工位承诺与唯一一次补测决策");
    line(os, "==============================================================");
    for (const Json& j : h.at("jobs").arr) {
        os << "  工位 " << j.at("job").s << " 足迹=" << j.at("footprint").s
           << " V=" << j.at("voltage").n << " 承诺=" << fmt6(j.at("committed_mean_um").n)
           << " ±" << fmt(j.at("allowed_deviation_um").n, 3)
           << " 期限=" << j.at("deadline_second").n << "s\n";
        for (const auto& [k, v] : j.at("interpretations").obj) {
            os << "    解释 " << std::left << setw(8) << k
               << " mean=" << fmt6(v.at("mean_um").n)
               << " d承诺=" << showpos << fmt6(v.at("deviation_from_commitment_um").n) << noshowpos
               << (v.at("within_allowed_deviation").b ? "  在允许内" : "  越界!") << '\n';
        }
        os << "    旧足迹覆盖目标区间: "
           << (j.at("old_footprints_cover_request").b ? "是" : "否（目标坐标无旧探针覆盖）")
           << "  => 判定 " << j.at("verdict").s << '\n';
    }
    line(os, "  可选补测:");
    for (const Json& o : h.at("measure_options").arr) {
        std::string flags;
        if (o.at("mean_discriminates").b) flags += "均值可区分 ";
        if (o.at("tilt_discriminates").b) flags += "倾斜可区分 ";
        if (o.at("charge_discriminates").b) flags += "电荷可区分 ";
        if (flags.empty()) flags = "三类测量均不能区分";
        os << "   * " << std::left << setw(16) << o.at("option").s
           << o.at("footprint").s << " @ " << o.at("voltage").n << "V"
           << " 耗时=" << o.at("duration_second").n << "s"
           << " 保基准=" << (o.at("can_keep_datum").b ? "是" : "否")
           << " 不确定度=" << o.at("uncertainty_um").n
           << " 均值分离=" << fmt6(o.at("separation_mean_um").n)
           << " 倾斜分离=" << fmt6(o.at("separation_tilt").n)
           << " 电荷分离=" << fmt6(o.at("separation_charge").n) << '\n';
        os << "       判别力: " << flags
           << (o.at("datum_preserving_and_decisive").b ? "  [满足保基准+期限+可区分，可作为唯一补测]"
                                                       : "  [不满足本次唯一补测条件]") << '\n';
    }
    line(os, "  决策: 决定性的保基准窄足迹补测 = " + h.at("decisive_datum_preserving_measurement").s);
    for (const Json& c : h.at("conclusions").arr) line(os, "  · " + c.s);
}

void renderGuard(std::ostringstream& os, const Json& g) {
    line(os, "\n==============================================================");
    line(os, " 分区试台(guard_stage)：浮置护环 / 窗口 / 接线隔离");
    line(os, "==============================================================");
    os << "  当前夹具=" << g.at("current_fixture").s << " 护环接线="
       << g.at("current_guard_lead").s << '\n';
    for (const Json& f : g.at("evidence_frames").arr) {
        os << "  帧 " << std::left << setw(12) << f.at("reading").s
           << " [" << f.at("window_from_sec").n << "," << f.at("window_to_sec").n
           << "] 收到=" << f.at("received_sec").n << " lead=" << setw(8) << f.at("lead").s
           << " 同接线=" << (f.at("same_wiring_as_retained").b ? "Y" : "N")
           << " 晚到=" << (f.at("late_arrival").b ? "Y" : "N") << '\n';
        os << "      处置: " << f.at("disposition").s << '\n';
    }
    for (const Json& h : g.at("handoff_jobs").arr) {
        os << "\n  交接作业 " << h.at("job").s << " 窗口=[" << h.at("window_from").n << ","
           << h.at("window_to").n << "] 选择=" << h.at("selection").s
           << " 绑定阈值=" << h.at("nominal_far_threshold").n
           << " (夹具 " << h.at("bound_fixture").s << "/" << h.at("bound_guard_lead").s << ")\n";
        for (const Json& s : h.at("socket_trajectories").arr) {
            os << "    支路 " << std::left << setw(9) << s.at("socket_wiring").s
               << " far[" << fmt(s.at("far_min_um").n, 3) << "," << fmt(s.at("far_max_um").n, 3)
               << "] 阈值以上占比=" << fixed << setprecision(2)
               << s.at("far_fraction_above_threshold").n
               << (s.at("threshold_envelope_pass").b ? "  通过" : "  不通过")
               << " 护环电荷范围[" << fmt(s.at("guard_charge_min").n, 3) << ","
               << fmt(s.at("guard_charge_max").n, 3) << "]"
               << (s.at("guard_charge_within_fixture_range").b ? " 在允许域" : " 超出允许域") << '\n';
        }
        os << "    按时同接线覆盖=" << (h.at("timely_same_wiring_coverage").b ? "是" : "否")
           << "  => 判定 " << h.at("verdict").s << '\n';
        os << "    依据: " << h.at("basis").s << '\n';
    }
    for (const Json& c : g.at("conclusions").arr) line(os, "  · " + c.s);
}

void renderQuery(std::ostringstream& os, const Json& rep) {
    line(os, "==============================================================");
    line(os, " 新读数 / 区间查询答复");
    line(os, "==============================================================");
    for (const Json& a : rep.at("answers").arr) {
        if (a.has("error")) { line(os, a.at("installation").s + ": " + a.at("error").s); continue; }
        os << "\n[" << a.at("installation").s << "] 足迹=" << a.at("footprint").s
           << " V=" << a.at("exc_volt").n << '\n';
        os << "  可用标尺类型: " << a.at("ruler_kind").s
           << "  段/标尺: ";
        for (const Json& id : a.at("ruler_segments").arr) os << id.s << " ";
        os << '\n';
        os << "  答复位移 = " << fmt6(a.at("answer_displacement_um").n) << " µm"
           << "  允许带 [" << fmt6(a.at("band_low_um").n) << ","
           << fmt6(a.at("band_high_um").n) << "] (半宽 "
           << fmt(a.at("ruler_band_um").n, 4) << " µm)\n";
        if (a.has("shared_endpoint_note")) line(os, "  共有端点: " + a.at("shared_endpoint_note").s);
        for (const Json& b : a.at("basis").arr) os << "  依据: " << b.s << '\n';
        if (a.has("new_reading_check")) {
            const Json& rc = a.at("new_reading_check");
            os << "  新读数核对: 观测=" << rc.at("new_mean_um").n
               << " 残差=" << fmt6(rc.at("residual_um").n)
               << " => " << (rc.at("within_ruler_band").b ? "在可用标尺带内，可继续补偿"
                                                           : "越出标尺带，该段转独立物理标尺/检修单")
               << '\n';
        }
    }
}

}  // namespace

std::string renderText(const Json& j, const std::string& kind) {
    std::ostringstream os;
    if (kind == "verify") {
        renderVerify(os, j);
    } else if (kind == "query") {
        renderQuery(os, j);
    } else if (kind == "holdover") {
        renderHoldover(os, j);
    } else if (kind == "guard") {
        renderGuard(os, j);
    } else {
        // full review report
        line(os, "##################################################################");
        line(os, " 压电微执行器维修台 · 旧标定复用复核报告 (calib_review)");
        line(os, " 生成时间(UTC): " + j.at("generated_utc").s + "  根目录: " + j.at("root").s);
        line(os, "##################################################################");
        os << "数值门槛总判定: "
           << (j.at("gates").at("all_cases_pass").b ? "全部满足 (细网格场误差<=2%, 积分<=1%, 收敛阶>=1.8)"
                                                    : "存在未达标项，见 JSON gates")
           << '\n';
        for (const Json& c : j.at("cases").arr) renderCaseReview(os, c);
        // readback batch answers (renderQuery prints its own section header)
        Json fake = Json::object();
        fake.set("answers", j.at("readback"));
        renderQuery(os, fake);
        renderHoldover(os, j.at("holdover"));
        renderGuard(os, j.at("guard"));
        line(os, "\n==============================================================");
        line(os, " 总体结论与操作员动作");
        line(os, "==============================================================");
        for (const Json& c : j.at("conclusions").arr) line(os, "· " + c.s);
        line(os);
        line(os, "机器可读结果: review_report.json; 回查台账: ledger.json / approved_intervals.csv");
    }
    return os.str();
}

}  // namespace calib
