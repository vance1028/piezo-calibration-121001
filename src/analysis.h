// High-level review logic: mesh verification, candidate discrimination,
// segment continuity verdicts, readback answers, holdover and guard analyses.
#pragma once

#include "json.h"
#include "project.h"
#include <string>
#include <vector>

namespace calib {

// Full end-to-end review of every sheet in the project root.
Json buildReviewReport(Project& p);

// Numerical mesh-convergence verification (caseFilter empty => all cases).
Json verifyReport(Project& p, const std::string& caseFilter);

// Answer readback requests using the current review (fresh computation).
Json queryAnswers(Project& p, const std::vector<ReadRequest>& reqs,
                  const std::vector<std::string>& readings);

// Focused analyses (also embedded in the full review).
Json holdoverReport(const Project& p);
Json guardReport(const Project& p);

// Persist the audit ledger and the machine report under outDir.
void writeReviewOutputs(const Json& review, const std::string& outDir);

// Chinese operator-facing text rendering of a review/query/section JSON.
std::string renderText(const Json& j, const std::string& kind);

}  // namespace calib
