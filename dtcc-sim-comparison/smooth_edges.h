// Included inside dtcc_qes by experimental_curl.h in the disposable build.
// Take the largest sign-preserving potential below the original magnitudes
// that satisfies the imposed local slope bounds. Missing loops have zero potential.
template <class Grid, class Edges>
static long taper_potential(const Grid &d, Edges &active, double factor) {
  const long nx = d.nx(), plane = nx * d.ny();
  using Item = std::pair<double, long>;
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;

  // Horizontal steps control w. Vertical steps control u or v. Never connect
  // a u loop to a v loop, nor bridge a hole or a change of circulation sign.
  auto neighbors = [&](long key, auto visit) {
    const auto &edge = active.at(key);
    const int axis = key % 2, k = (key / 2) / plane;
    const long step = axis ? nx : 1;
    for (int sign : {-1, 1}) {
      visit(key + sign * 2 * step, (axis ? d.dy() : d.dx()), edge.w, false);
      visit(key + sign * 2 * plane, d.dz_array[k - (sign < 0)], edge.h, true);
    }
  };

  // Each original value and each zero boundary is a source. Bound opposing
  // signs against a shared zero midway between their edges.
  for (auto &entry : active) {
    const long key = entry.first;
    auto &edge = entry.second;
    double value = std::abs(edge.psi);
    neighbors(key, [&](long next, double distance, double slope, bool) {
      auto it = active.find(next);
      if (it == active.end())
        value = std::min(value, factor * slope * distance);
      else if (std::signbit(it->second.psi) != std::signbit(edge.psi))
        value = std::min(value, 0.5 * factor * slope * distance);
    });
    edge.limit = value;
    queue.emplace(value, key);
  }
  // Multi-source shortest paths propagate the constraints in physical metres.
  while (!queue.empty()) {
    const auto value = queue.top().first;
    const auto key = queue.top().second;
    queue.pop();
    const auto &edge = active.at(key);
    if (value > edge.limit)
      continue;
    neighbors(key, [&](long next, double distance, double slope, bool vertical) {
      auto it = active.find(next);
      if (it == active.end())
        return;
      auto &other = it->second;
      if (std::signbit(edge.psi) != std::signbit(other.psi))
        return;
      const double cap = value + factor * distance * std::max(slope, vertical ? other.h : other.w);
      if (cap < other.limit) {
        other.limit = cap;
        queue.emplace(cap, next);
      }
    });
  }
  long changed = 0;
  for (auto &entry : active) {
    auto &edge = entry.second;
    if (edge.limit < std::abs(edge.psi))
      ++changed;
    edge.psi = std::copysign(edge.limit, edge.psi);
  }
  return changed;
}
