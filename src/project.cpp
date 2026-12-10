#include "project.h"
#include <algorithm>
#include <dirent.h>
#include <sys/stat.h>

namespace calib {

static std::vector<std::string> listDirs(const std::string& path) {
    std::vector<std::string> out;
    DIR* d = opendir(path.c_str());
    if (!d) return out;
    while (dirent* e = readdir(d)) {
        if (e->d_type == DT_DIR) {
            std::string name = e->d_name;
            if (name != "." && name != "..") out.push_back(name);
        }
    }
    closedir(d);
    std::sort(out.begin(), out.end());
    return out;
}

Project Project::load(const std::string& root) {
    Project p;
    p.root = root;

    // acceptance uncertainty
    {
        CsvTable t = CsvTable::read(root + "/acceptance_uncertainty.csv");
        for (const auto& r : t.rows) {
            std::string m = t.get(r, "measurement");
            double v = asNum(t.get(r, "absolute_tolerance"));
            if (m == "mean_um") p.tol.mean_um = v;
            else if (m == "tilt_um_per_mm") p.tol.tilt = v;
            else if (m == "charge_nc_per_mm") p.tol.charge = v;
        }
    }
    // candidates
    {
        CsvTable t = CsvTable::read(root + "/candidate_parameters.csv");
        for (const auto& r : t.rows) {
            Candidate c;
            c.label = t.get(r, "label");
            c.mat.lambda = asNum(t.get(r, "lambda"));
            c.mat.mu = asNum(t.get(r, "mu"));
            c.mat.epsilon = asNum(t.get(r, "epsilon"));
            c.mat.e_yy = asNum(t.get(r, "e_yy"));
            p.candidates.push_back(c);
        }
    }
    // legacy calibration
    {
        CsvTable t = CsvTable::read(root + "/legacy_calibration.csv");
        for (const auto& r : t.rows) {
            LegacySegment s;
            s.segment = t.get(r, "segment");
            s.footprint = t.get(r, "footprint");
            s.vmin = asNum(t.get(r, "min_volt"));
            s.vmax = asNum(t.get(r, "max_volt"));
            s.slope = asNum(t.get(r, "um_per_volt"));
            s.unc = asNum(t.get(r, "expanded_uncertainty_um"));
            p.legacy.push_back(s);
        }
    }
    // mesh levels
    {
        CsvTable t = CsvTable::read(root + "/mesh_levels.csv");
        for (const auto& r : t.rows) {
            MeshLevel m;
            m.level = static_cast<int>(asNum(t.get(r, "level")));
            m.nx = static_cast<int>(asNum(t.get(r, "nx")));
            m.ny = static_cast<int>(asNum(t.get(r, "ny")));
            p.meshes.push_back(m);
        }
    }
    // readback requests
    {
        CsvTable t = CsvTable::read(root + "/readback_requests.csv");
        for (const auto& r : t.rows) {
            ReadRequest q;
            q.installation = t.get(r, "installation");
            q.footprint = t.get(r, "footprint");
            q.V = asNum(t.get(r, "exc_volt"));
            p.requests.push_back(q);
        }
    }
    // cases
    for (const auto& name : listDirs(root + "/cases")) {
        std::string cdir = root + "/cases/" + name;
        if (!fileExists(cdir + "/measurements.csv")) continue;
        CaseData c;
        c.name = name;
        c.dir = cdir;
        {
            CsvTable t = CsvTable::read(cdir + "/geometry.csv");
            for (const auto& r : t.rows) {
                Footprint f;
                f.name = t.get(r, "footprint");
                f.x0 = asNum(t.get(r, "root_x"));
                f.x1 = asNum(t.get(r, "end_x"));
                c.footprints.push_back(f);
            }
        }
        {
            CsvTable t = CsvTable::read(cdir + "/material.csv");
            if (!t.rows.empty()) {
                const auto& r = t.rows[0];
                c.material.lambda = asNum(t.get(r, "lambda"));
                c.material.mu = asNum(t.get(r, "mu"));
                c.material.epsilon = asNum(t.get(r, "epsilon"));
                c.material.e_yy = asNum(t.get(r, "e_yy"));
            }
        }
        {
            CsvTable t = CsvTable::read(cdir + "/measurements.csv");
            for (const auto& r : t.rows) {
                MeasRow m;
                m.V = asNum(t.get(r, "exc_volt"));
                m.fp = t.get(r, "footprint");
                m.mean_um = asNum(t.get(r, "mean_um"));
                m.tilt = asNum(t.get(r, "tilt_um_per_mm"));
                m.charge = asNum(t.get(r, "charge_nc_per_mm"));
                c.measurements.push_back(m);
            }
        }
        {
            CsvTable t = CsvTable::read(cdir + "/forcing.csv");
            for (const auto& r : t.rows) {
                ForceRow f;
                f.V = asNum(t.get(r, "exc_volt"));
                f.x = asNum(t.get(r, "x"));
                f.y = asNum(t.get(r, "y"));
                f.fx = asNum(t.get(r, "fx"));
                f.fy = asNum(t.get(r, "fy"));
                f.q = asNum(t.get(r, "charge_source"));
                c.forces.push_back(f);
            }
        }
        {
            CsvTable t = CsvTable::read(cdir + "/boundary.csv");
            for (const auto& r : t.rows) {
                BoundRow b;
                b.V = asNum(t.get(r, "exc_volt"));
                b.side = t.get(r, "side");
                b.c = asNum(t.get(r, "coordinate"));
                b.tx = asNum(t.get(r, "traction_x"));
                b.ty = asNum(t.get(r, "traction_y"));
                c.boundaries.push_back(b);
            }
        }
        {
            CsvTable t = CsvTable::read(cdir + "/reference_field.csv");
            for (const auto& r : t.rows) {
                RefRow rf;
                rf.V = asNum(t.get(r, "exc_volt"));
                rf.x = asNum(t.get(r, "x"));
                rf.y = asNum(t.get(r, "y"));
                rf.ux = asNum(t.get(r, "ux"));
                rf.uy = asNum(t.get(r, "uy"));
                rf.phi = asNum(t.get(r, "potential"));
                c.reference.push_back(rf);
            }
        }
        p.cases.push_back(std::move(c));
    }
    std::sort(p.cases.begin(), p.cases.end(),
              [](const CaseData& a, const CaseData& b) { return a.name < b.name; });

    // holdover
    {
        CsvTable t = CsvTable::read(root + "/holdover/reference_footprints.csv");
        for (const auto& r : t.rows) {
            HovFootprintRow h;
            h.candidate = t.get(r, "candidate");
            h.V = asNum(t.get(r, "voltage"));
            h.footprint = t.get(r, "footprint");
            h.x0 = asNum(t.get(r, "x_low"));
            h.x1 = asNum(t.get(r, "x_high"));
            h.mean_um = asNum(t.get(r, "mean_um"));
            h.tilt = asNum(t.get(r, "tilt_um_per_mm"));
            h.charge = asNum(t.get(r, "charge_nc_per_mm"));
            p.hovRows.push_back(h);
        }
    }
    {
        CsvTable t = CsvTable::read(root + "/holdover/next_use.csv");
        for (const auto& r : t.rows) {
            NextUseJob j;
            j.job = t.get(r, "job");
            j.footprint = t.get(r, "footprint");
            j.V = asNum(t.get(r, "voltage"));
            j.legacy_mean = asNum(t.get(r, "legacy_mean_um"));
            j.allowed_dev = asNum(t.get(r, "allowed_deviation_um"));
            j.deadline = asNum(t.get(r, "deadline_second"));
            p.nextUse.push_back(j);
        }
    }
    {
        CsvTable t = CsvTable::read(root + "/holdover/measure_options.csv");
        for (const auto& r : t.rows) {
            MeasureOption o;
            o.option = t.get(r, "option");
            o.footprint = t.get(r, "footprint");
            o.V = asNum(t.get(r, "voltage"));
            o.duration = asNum(t.get(r, "duration_second"));
            o.keep_datum = asNum(t.get(r, "can_keep_datum"));
            o.unc = asNum(t.get(r, "uncertainty_um"));
            p.options.push_back(o);
        }
    }
    {
        CsvTable t = CsvTable::read(root + "/holdover/sweep_limits.csv");
        for (const auto& r : t.rows) {
            SweepLimit s;
            s.variable = t.get(r, "variable");
            s.lo = asNum(t.get(r, "lower"));
            // The top_displacement_limit row is one-sided (only a lower/limit
            // column); a missing upper bound means the same single limit.
            std::string up = t.getOpt(r, "upper");
            s.hi = up.empty() ? s.lo : asNum(up);
            p.sweep.push_back(s);
        }
    }
    // guard stage
    {
        CsvTable t = CsvTable::read(root + "/guard_stage/electrodes.csv");
        for (const auto& r : t.rows) {
            ElectrodeSeg e;
            e.fixture = t.get(r, "fixture");
            e.electrode = t.get(r, "electrode");
            e.x0 = asNum(t.get(r, "x_first"));
            e.x1 = asNum(t.get(r, "x_last"));
            e.condition = t.get(r, "field_condition");
            e.qmin = asNum(t.get(r, "signed_free_charge_min"));
            e.qmax = asNum(t.get(r, "signed_free_charge_max"));
            e.lead = t.get(r, "lead_id");
            p.electrodes.push_back(e);
        }
    }
    {
        CsvTable t = CsvTable::read(root + "/guard_stage/charge_late_frames.csv");
        for (const auto& r : t.rows) {
            LateFrame f;
            f.reading = t.get(r, "reading");
            f.from = asNum(t.get(r, "from_sec"));
            f.to = asNum(t.get(r, "to_sec"));
            f.received = asNum(t.get(r, "received_sec"));
            f.lead = t.get(r, "lead");
            f.trust = t.get(r, "trust");
            p.frames.push_back(f);
        }
    }
    {
        CsvTable t = CsvTable::read(root + "/guard_stage/handoffs.csv");
        for (const auto& r : t.rows) {
            Handoff h;
            h.job = t.get(r, "job");
            h.w0 = asNum(t.get(r, "window_from"));
            h.w1 = asNum(t.get(r, "window_to"));
            h.selection = t.get(r, "selection");
            h.hold_datum = static_cast<int>(asNum(t.get(r, "hold_datum")));
            h.far_threshold = asNum(t.get(r, "nominal_far_threshold"));
            p.handoffs.push_back(h);
        }
    }
    {
        CsvTable t = CsvTable::read(root + "/guard_stage/transfer_reference.csv");
        for (const auto& r : t.rows) {
            TransferRow tr;
            tr.socket = t.get(r, "socket");
            tr.t = asNum(t.get(r, "seconds"));
            tr.drive = asNum(t.get(r, "drive_v"));
            tr.guard_q = asNum(t.get(r, "guard_nc_per_mm"));
            tr.guard_v = asNum(t.get(r, "guard_v"));
            tr.near_um = asNum(t.get(r, "near_um"));
            tr.far_um = asNum(t.get(r, "far_um"));
            p.transfer.push_back(tr);
        }
    }
    return p;
}

std::string Project::clampingSignature(const CaseData& c) const {
    std::string key = c.name + "|mat=" + std::to_string(c.material.lambda) + "," +
                      std::to_string(c.material.mu) + "," + std::to_string(c.material.epsilon) + "," +
                      std::to_string(c.material.e_yy) + "|fp";
    for (const auto& f : c.footprints) {
        key += ":" + f.name + "[" + std::to_string(f.x0) + "," + std::to_string(f.x1) + "]";
    }
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%016llx", static_cast<unsigned long long>(fnv1a(key)));
    return std::string(buf);
}

}  // namespace calib
