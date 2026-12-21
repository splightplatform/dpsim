#pragma once

namespace CPS {
namespace Base {
namespace Ph3 {

/// How a three-phase transformer winding is connected to its line terminals.
///
/// Conventions shared by Base::Ph3::Transformer and Base::Ph3::Transformer3W:
///
/// - ratio(w) = |N_ref / N_w| · e^{jθ_w} with θ_w is in radians
/// - descibes how far the reference winding leads winding w
/// - The phase shift goes only through setParameters (ratioAbs, ratioPhase).
/// - The connection type only decides the zero sequence
/// - setParameters and setWindingConnections must be called before
///   createSubComponents().
///
/// The turns matrix built from these values is Math::turnsRatioMatrix().
enum class WindingConnection { WyeGrounded, Wye, Delta };

} // namespace Ph3
} // namespace Base
} // namespace CPS
