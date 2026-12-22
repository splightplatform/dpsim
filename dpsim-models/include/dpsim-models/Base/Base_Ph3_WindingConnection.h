#pragma once

namespace CPS {
namespace Base {
namespace Ph3 {

/// How a three-phase transformer winding is connected to its line terminals
///
/// - ratio(w) = |N_ref / N_w| · e^{jθ_w} with θ_w is in radians
/// - descibes how far the reference winding leads winding w
/// - The phase shift goes only through setParameters (ratioAbs, ratioPhase).

/// - setParameters and setWindingConnections must be called before
///   createSubComponents()

/// - The connection type only decides the zero sequence. Each winding gets
///   an ideal stage (EMT::Ph3::IdealStage) from inner side p to terminal t:
///
///     Connection  Cp   Mt  Ci  Zero sequence
///     YN          I    T1  0   passes, scaled by N
///     D           I    R   0   inner side pinned to 0, line side open
///     Y           P12  R   P0  i0 = 0, open on both sides
///

/// - Floating guard: if no winding is YN or D, the reference winding's stage
///   uses the D form. No i0 can flow anyway; this only pins the inner
///   zero-sequence voltage so the system matrix is not singular.

enum class WindingConnection { WyeGrounded, Wye, Delta };

} // namespace Ph3
} // namespace Base
} // namespace CPS
