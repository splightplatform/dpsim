#include <dpsim-models/EMT/EMT_Ph3_IdealStage.h>
#include <dpsim-models/MathUtils.h>

using namespace CPS;
using CPS::Base::Ph3::WindingConnection;

EMT::Ph3::IdealStage EMT::Ph3::idealStage(Real N, Real theta,
                                          WindingConnection connection,
                                          Bool groundGuard) {
  const Matrix I = Matrix::Identity(3, 3);
  const Matrix P0 = Matrix::Constant(3, 3, 1. / 3.);

  if (groundGuard)
    connection = WindingConnection::Delta;

  switch (connection) {
  case WindingConnection::WyeGrounded:
    return {I, Math::turnsRatioMatrix(N, theta, 1.), Matrix::Zero(3, 3)};
  case WindingConnection::Wye:
    return {I - P0, Math::turnsRatioMatrix(N, theta, 0.), P0};
  case WindingConnection::Delta:
  default:
    return {I, Math::turnsRatioMatrix(N, theta, 0.), Matrix::Zero(3, 3)};
  }
}

void EMT::Ph3::stampIdealStage(SparseMatrixRow &systemMatrix,
                               const IdealStage &stage,
                               const std::array<UInt, 3> &p,
                               const std::array<UInt, 3> &t,
                               const std::array<UInt, 3> &i,
                               Bool terminalGrounded) {
  for (UInt r = 0; r < 3; r++) {
    Math::setMatrixElement(systemMatrix, p[r], i[r], -1.);

    for (UInt c = 0; c < 3; c++) {
      if (stage.Cp(r, c) != 0.)
        Math::setMatrixElement(systemMatrix, i[r], p[c], stage.Cp(r, c));
      if (stage.Ci(r, c) != 0.)
        Math::setMatrixElement(systemMatrix, i[r], i[c], stage.Ci(r, c));

      if (terminalGrounded)
        continue;
      if (stage.Mt(c, r) != 0.)
        Math::setMatrixElement(systemMatrix, t[r], i[c], stage.Mt(c, r));
      if (stage.Mt(r, c) != 0.)
        Math::setMatrixElement(systemMatrix, i[r], t[c], -stage.Mt(r, c));
    }
  }
}
