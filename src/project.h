// All tabular inputs of one repair sheet / project root.
#pragma once

#include "csv.h"
#include <map>
#include <string>
#include <vector>

namespace calib {

struct Footprint {
    std::string name;
    double x0 = 0, x1 = 1;  // normalized endpoints on the top surface
};

struct Material {
    double lambda = 2.0, mu = 1.0, epsilon = 1.3, e_yy = 0.6;
    std::string label;
};

struct MeasRow {
    double V = 0;
    std::string fp;
    double mean_um = 0, tilt = 0, charge = 0;
};

struct ForceRow {
    double V = 0, x = 0, y = 0, fx = 0, fy = 0, q = 0;
};

struct BoundRow {
    double V = 0;
    std::string side;  // left | right | top
    double c = 0;      // y for left/right, x for top
    double tx = 0, ty = 0;
};

struct RefRow {
    double V = 0, x = 0, y = 0, ux = 0, uy = 0, phi = 0;
};

struct CaseData {
    std::string name;   // directory name, e.g. inspection_a
    std::string dir;
    std::vector<Footprint> footprints;
    Material material;
    std::vector<MeasRow> measurements;
    std::vector<ForceRow> forces;
    std::vector<BoundRow> boundaries;
    std::vector<RefRow> reference;
};

struct LegacySegment {
    std::string segment, footprint;
    double vmin = 0, vmax = 0, slope = 0, unc = 0;
};

struct MeshLevel {
    int level = 1, nx = 16, ny = 8;
};

struct ReadRequest {
    std::string installation, footprint;
    double V = 0;
};

struct Candidate {
    std::string label;
    Material mat;
};

struct Tolerance { double mean_um = 0.035, tilt = 0.025, charge = 0.04; };

// ---- holdover ----
struct HovFootprintRow {
    std::string candidate;   // seated | shifted
    double V = 0;
    std::string footprint;
    double x0 = 0, x1 = 0;
    double mean_um = 0, tilt = 0, charge = 0;
};
struct NextUseJob {
    std::string job, footprint;
    double V = 0, legacy_mean = 0, allowed_dev = 0, deadline = 0;
};
struct MeasureOption {
    std::string option, footprint;
    double V = 0, duration = 0, keep_datum = 0, unc = 0;
};
struct SweepLimit { std::string variable; double lo = 0, hi = 0; };

// ---- guard stage ----
struct ElectrodeSeg {
    std::string fixture, electrode;
    double x0 = 0, x1 = 0;
    std::string condition;
    double qmin = 0, qmax = 0;
    std::string lead;
};
struct LateFrame {
    std::string reading;
    double from = 0, to = 0, received = 0;
    std::string lead, trust;
};
struct Handoff {
    std::string job;
    double w0 = 0, w1 = 0;
    std::string selection;
    int hold_datum = 0;
    double far_threshold = 0;
};
struct TransferRow {
    std::string socket;
    double t = 0, drive = 0, guard_q = 0, guard_v = 0, near_um = 0, far_um = 0;
};

struct Project {
    std::string root;
    Tolerance tol;
    std::vector<Candidate> candidates;
    std::vector<LegacySegment> legacy;
    std::vector<MeshLevel> meshes;
    std::vector<ReadRequest> requests;
    std::vector<CaseData> cases;
    // holdover
    std::vector<HovFootprintRow> hovRows;
    std::vector<NextUseJob> nextUse;
    std::vector<MeasureOption> options;
    std::vector<SweepLimit> sweep;
    // guard
    std::vector<ElectrodeSeg> electrodes;
    std::vector<LateFrame> frames;
    std::vector<Handoff> handoffs;
    std::vector<TransferRow> transfer;

    static Project load(const std::string& root);
    const CaseData* findCase(const std::string& name) const {
        for (const auto& c : cases) if (c.name == name) return &c;
        return nullptr;
    }
    std::string clampingSignature(const CaseData& c) const;
};

}  // namespace calib
