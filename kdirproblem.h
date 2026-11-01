#pragma once

#include "Problem.h"
#include "Solution.h"
#include "Variable.h"
#include "RealSolutionType.h"
#include "green.h"
#include "caches.h"

class kDirProblem : public Problem{
    public:
        kDirProblem::kDirProblem(std::shared_ptr<const ThroughputContainer> params)
         : params_(params);

        ~kDirProblem();

        void evaluate(Solution* solution) override;
        void evaluateConstraints(Solution* solution) override;

    private:
        std::shared_ptr<const ThroughputContainer> params_;
};