#pragma once

#include <array>

#include <dpsim-models/Base/Base_Ph3_WindingConnection.h>
#include <dpsim-models/Definitions.h>

namespace CPS {
namespace EMT {
namespace Ph3 {

/// Ideal stage from a winding's inner side p to its terminal t, with its own
/// 3-phase current unknown i
///
///                    v_p    v_t    i
/// KCL at p      [   ·      ·    −I  ]
/// KCL at t      [   ·      ·    Mtᵀ ]
/// stage rows    [  Cp    −Mt    Ci  ]  
struct IdealStage {
  Matrix Cp, Mt, Ci;
};


IdealStage idealStage(Real N, Real theta,
                      Base::Ph3::WindingConnection connection,
                      Bool groundGuard);

/// Zero entries are skipped. With a grounded terminal only the t rows and
/// columns are skipped
void stampIdealStage(SparseMatrixRow &systemMatrix, const IdealStage &stage,
                     const std::array<UInt, 3> &p, const std::array<UInt, 3> &t,
                     const std::array<UInt, 3> &i, Bool terminalGrounded);

} // namespace Ph3
} // namespace EMT
} // namespace CPS
