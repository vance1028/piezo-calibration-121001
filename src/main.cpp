#include "analysis.h"
#include "csv.h"
#include "project.h"
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

using namespace calib;

namespace {

void usage() {
    std::cout <<
        "calib_review — 压电微执行器维修台旧标定复用复核工具\n\n"
        "用法:\n"
        "  calib_review review  --root DIR [--out DIR] [--format text|json]\n"
        "                       读取整份检修单，输出可用区间、候选偏差、holdover 与 guard 结论，\n"
        "                       并写出 review_report.json / ledger.json / approved_intervals.csv\n"
        "  calib_review verify  --root DIR [--case inspection_a|inspection_b] [--format text|json]\n"
        "                       三网格 FEM 核验：场误差、足迹积分、收敛阶（阈值 2%/1%/1.8）\n"
        "  calib_review query   --root DIR [--requests FILE] [--installation N --footprint F --volt V]\n"
        "                       [--mean-um X] [--tilt X] [--charge X] [--format text|json]\n"
        "  calib_review holdover --root DIR [--format text|json]\n"
        "  calib_review guard    --root DIR [--format text|json]\n"
        "  calib_review ledger   --csv PATH  (打印已回查的 approved_intervals.csv)\n"
        "  calib_review help\n";
}

struct Args {
    std::string root = ".";
    std::string out;
    std::string format = "text";
    std::string caseFilter;
    std::string requests;
    std::string installation, footprint;
    double volt = 0;
    bool hasVolt = false;
    double mean = 0, tilt = 0, charge = 0;
    bool hasMean = false, hasTilt = false, hasCharge = false;
    std::string csvPath;
};

std::string getArg(int argc, char** argv, const std::string& name) {
    for (int i = 0; i + 1 < argc; ++i)
        if (name == argv[i]) return argv[i + 1];
    return "";
}

bool hasFlag(int argc, char** argv, const std::string& name) {
    for (int i = 1; i < argc; ++i) if (name == argv[i]) return true;
    return false;
}

Args parseArgs(int argc, char** argv) {
    Args a;
    a.root = getArg(argc, argv, "--root");
    if (a.root.empty()) a.root = ".";
    a.out = getArg(argc, argv, "--out");
    a.format = getArg(argc, argv, "--format");
    if (a.format.empty()) a.format = "text";
    a.caseFilter = getArg(argc, argv, "--case");
    a.requests = getArg(argc, argv, "--requests");
    a.installation = getArg(argc, argv, "--installation");
    a.footprint = getArg(argc, argv, "--footprint");
    std::string v = getArg(argc, argv, "--volt");
    if (!v.empty()) { a.volt = asNum(v); a.hasVolt = true; }
    std::string m = getArg(argc, argv, "--mean-um");
    if (!m.empty()) { a.mean = asNum(m); a.hasMean = true; }
    std::string t = getArg(argc, argv, "--tilt");
    if (!t.empty()) { a.tilt = asNum(t); a.hasTilt = true; }
    std::string q = getArg(argc, argv, "--charge");
    if (!q.empty()) { a.charge = asNum(q); a.hasCharge = true; }
    a.csvPath = getArg(argc, argv, "--csv");
    return a;
}

void printJson(const Json& j) { std::cout << j.dumpString(); }

int cmdReview(const Args& a) {
    Project p = Project::load(a.root);
    Json report = buildReviewReport(p);
    std::string outDir = a.out.empty() ? a.root + "/calib_output" : a.out;
    writeReviewOutputs(report, outDir);
    if (a.format == "json") printJson(report);
    else std::cout << renderText(report, "review");
    std::cerr << "[calib_review] 台账已写入 " << outDir << "/approved_intervals.csv\n";
    return 0;
}

int cmdVerify(const Args& a) {
    Project p = Project::load(a.root);
    Json rep = verifyReport(p, a.caseFilter);
    if (a.format == "json") printJson(rep);
    else std::cout << renderText(rep, "verify");
    return rep.at("overall_pass").b ? 0 : 1;
}

int cmdHoldover(const Args& a) {
    Project p = Project::load(a.root);
    Json h = holdoverReport(p);
    if (a.format == "json") printJson(h);
    else std::cout << renderText(h, "holdover");
    return 0;
}

int cmdGuard(const Args& a) {
    Project p = Project::load(a.root);
    Json g = guardReport(p);
    if (a.format == "json") printJson(g);
    else std::cout << renderText(g, "guard");
    return 0;
}

int cmdQuery(const Args& a) {
    Project p = Project::load(a.root);
    std::vector<ReadRequest> reqs;
    std::vector<std::string> readings;
    if (!a.requests.empty()) {
        CsvTable t = CsvTable::read(a.requests);
        for (const auto& r : t.rows) {
            ReadRequest q;
            q.installation = t.get(r, "installation");
            q.footprint = t.get(r, "footprint");
            q.V = asNum(t.get(r, "exc_volt"));
            reqs.push_back(q);
            readings.emplace_back();
        }
    } else if (!a.installation.empty() && !a.footprint.empty() && a.hasVolt) {
        ReadRequest q{a.installation, a.footprint, a.volt};
        reqs.push_back(q);
        std::string rd;
        if (a.hasMean) rd += "mean=" + std::to_string(a.mean);
        if (a.hasTilt) { if (!rd.empty()) rd += ","; rd += "tilt=" + std::to_string(a.tilt); }
        if (a.hasCharge) { if (!rd.empty()) rd += ","; rd += "charge=" + std::to_string(a.charge); }
        readings.push_back(rd);
    } else {
        // default: the project's own readback_requests.csv
        CsvTable t = CsvTable::read(a.root + "/readback_requests.csv");
        for (const auto& r : t.rows) {
            ReadRequest q;
            q.installation = t.get(r, "installation");
            q.footprint = t.get(r, "footprint");
            q.V = asNum(t.get(r, "exc_volt"));
            reqs.push_back(q);
            readings.emplace_back();
        }
    }
    Json out = queryAnswers(p, reqs, readings);
    if (a.format == "json") printJson(out);
    else std::cout << renderText(out, "query");
    return 0;
}

int cmdLedger(const Args& a) {
    std::string path = a.csvPath;
    if (path.empty()) path = (a.root == "." ? "calib_output/approved_intervals.csv"
                                             : a.root + "/calib_output/approved_intervals.csv");
    std::ifstream in(path);
    if (!in) {
        std::cerr << "台账不存在: " << path << "；请先运行 calib_review review。\n";
        return 2;
    }
    std::cout << in.rdbuf();
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2 || hasFlag(argc, argv, "-h") || hasFlag(argc, argv, "--help") ||
        std::string(argv[1]) == "help") {
        usage();
        return argc < 2 ? 0 : 0;
    }
    std::string cmd = argv[1];
    // Rewrite argv so getArg scans from argv[1] harmlessly (it scans all).
    Args a = parseArgs(argc, argv);
    try {
        if (cmd == "review") return cmdReview(a);
        if (cmd == "verify") return cmdVerify(a);
        if (cmd == "query") return cmdQuery(a);
        if (cmd == "holdover") return cmdHoldover(a);
        if (cmd == "guard") return cmdGuard(a);
        if (cmd == "ledger") return cmdLedger(a);
        std::cerr << "未知子命令: " << cmd << "\n\n";
        usage();
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "calib_review 失败: " << e.what() << '\n';
        return 2;
    }
}
