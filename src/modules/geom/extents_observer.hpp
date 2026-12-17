#ifndef QPP_EXTENTS_OBS_H
#define QPP_EXTENTS_OBS_H

#if defined(PY_EXPORT) || defined(QPPCAD_PY_EXPORT)
#pragma push_macro("slots")
#undef slots
#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pyqpp/py_indexed_property.hpp>
namespace py = pybind11;
#pragma pop_macro("slots")
#endif

#include <vector>
#include <string>
#include <geom/geom.hpp>
#include <geom/aabb.hpp>

namespace qpp {

/// Observer that tracks 3D axis-aligned bounding box of visible geometry
/// content.
///
/// Design:
///   - Lazy recompute: mutations only mark dirty; 'get_aabb()' recomputes
///     if needed. Caller reads via 'get_aabb()', never touches cache.
///   - Fast path for 'added'/'inserted': extends cached AABB in O(1) when
///     the cache is clean. If dirty, extension is skipped — full recompute
///     will happen on next 'get_aabb()'.
///   - 'changed'/'erased'/'shaded' mark dirty (cannot shrink/extend in O(1)
///     without a scan — an extreme atom could have moved inward or been
///     removed).
///   - 'reordered' is no-op: AABB is order-independent.
///
/// Lifetime:
///   - Registers with geometry on construction, deregisters in destructor.
///   - Observer MUST NOT outlive geometry. If geometry is destroyed first,
///     destructor would dereference a dangling 'geom'. (Solution: make
///     '~geometry()' notify observers — tracked separately.)
///
/// Non-copyable / non-movable: registration is by 'this' pointer.
template <class REAL>
class extents_observer_t : public geometry_observer<REAL> {
public:

  // --- Configuration --------------------------------------------------

  /// If true (default), atoms with 'shadow == true' are excluded from
  /// AABB. Semantically "shadow" means hidden — the box bounds visible
  /// content. Flip at runtime requires 'mark_dirty()'.
  bool exclude_shadowed = true;

  // --- Lifecycle ------------------------------------------------------

  explicit extents_observer_t(geometry<REAL> &g) : geom(&g) {
    g.add_observer(*this);
  }

  ~extents_observer_t() override {
    if (geom)
      geom->remove_observer(*this);
  }

  extents_observer_t(const extents_observer_t&) = delete;
  extents_observer_t& operator=(const extents_observer_t&) = delete;
  extents_observer_t(extents_observer_t&&) = delete;
  extents_observer_t& operator=(extents_observer_t&&) = delete;

  // --- Query interface ------------------------------------------------

  /// Current AABB. Recomputes if dirty. Returned reference is valid
  /// until the next geometry mutation.
  const aabb_3d_t<REAL>& get_aabb() const {
    if (m_dirty) recompute();
    return m_aabb;
  }

  /// True if geometry contains at least one visible atom (per
  /// exclude_shadowed). Recomputes if dirty.
  bool has_data() const {
    if (m_dirty) recompute();
    return m_has_data;
  }

  /// Cheap check — true if AABB cache is out of date.
  bool is_dirty() const { return m_dirty; }

  // --- Manual invalidation / bulk operations --------------------------

  /// Invalidate cache. Next 'get_aabb()' will recompute from geometry.
  void mark_dirty() { m_dirty = true; }

  /// Bulk-shift optimization: geometry coordinates were shifted by
  /// 'shift' WITHOUT observer notifications (direct field mutation).
  ///
  /// If cache is clean and populated — sync it in O(1). Otherwise leave
  /// dirty: next 'get_aabb()' recomputes on already-shifted positions.
  ///
  /// Caller precondition: 'shift' has already been applied to atom
  /// coordinates ('coord(i) += shift'). This function does NOT touch
  /// geometry — only the cached AABB.
  void apply_shift(const vector3<REAL>& shift) {
    if (!m_dirty && m_has_data) {
      m_aabb.min += shift;
      m_aabb.max += shift;
    }
  }

  /// Rebind to a different geometry: deregister from old, register with
  /// new, invalidate cache. Idempotent (no-op if already bound to 'g').
  void rebind(geometry<REAL> &g) {
    if (geom == &g) return;
    if (geom) geom->remove_observer(*this);
    geom = &g;
    m_dirty = true;
    m_has_data = false;
    g.add_observer(*this);
  }

  /// Read-only access to observed geometry (debugging, checks).
  geometry<REAL> *get_geom() const { return geom; }

  // --- Observer interface ---------------------------------------------

  uint32_t get_flags() override {
    return geometry_observer_supports_add
         | geometry_observer_supports_insert
         | geometry_observer_supports_change
         | geometry_observer_supports_erase
         | geometry_observer_supports_shadow;

    // No supports_reorder: AABB is order-independent.
    // No supports_geom_destroy: not tracked (yet).
  }

  void added(before_after st, const STRING_EX&, const vector3<REAL> &r) override {
    if (st == after) on_new_atom(r);
  }

  void inserted(int, before_after st, const STRING_EX&, const vector3<REAL> &r) override {
    if (st == after) on_new_atom(r);
  }

  void changed(int, before_after st, const STRING_EX&, const vector3<REAL> &) override {
    if (st == after) m_dirty = true;
  }

  void erased(int, before_after st) override {
    if (st == after) m_dirty = true;
  }

  void shaded(int, before_after st, bool) override {
    if (st == after) m_dirty = true;
  }

  void reordered(const std::vector<int>&, before_after) override {
    // AABB is order-independent. No-op.
  }

private:

  // 'geom' is private: use 'rebind()' to change it. The old public-field
  // pattern (m_ext_obs->geom = ...) is unsafe — it doesn't deregister
  // from old geometry, doesn't register with new one, and doesn't
  // invalidate cache.
  geometry<REAL> *geom = nullptr;

  mutable aabb_3d_t<REAL> m_aabb;
  mutable bool m_dirty = true;
  mutable bool m_has_data = false;

  /// Fast path: extend cached AABB for a newly added atom.
  ///
  /// New atoms are always unshadowed (geometry::_add/_insert pushes
  /// shadow=false), so they belong to AABB regardless of exclude_shadowed.
  /// If dirty, cache cannot be trusted — leave dirty for recompute.
  void on_new_atom(const vector3<REAL> &r) {
    if (m_dirty) return;
    if (!m_has_data) {
      m_aabb.min = r;
      m_aabb.max = r;
      m_has_data = true;
    } else {
      for (int d = 0; d < 3; ++d) {
        if (r[d] < m_aabb.min[d]) m_aabb.min[d] = r[d];
        if (r[d] > m_aabb.max[d]) m_aabb.max[d] = r[d];
      }
    }
  }

  /// Full recompute from geometry positions.
  void recompute() const {
    m_has_data = false;
    m_aabb.min = vector3<REAL>::Zero();
    m_aabb.max = vector3<REAL>::Zero();

    const int n = geom->nat();
    for (int i = 0; i < n; ++i) {
      if (exclude_shadowed && geom->shadow(i))
        continue;
      const vector3<REAL> p = geom->pos(i);
      if (!m_has_data) {
        m_aabb.min = p;
        m_aabb.max = p;
        m_has_data = true;
      } else {
        for (int d = 0; d < 3; ++d) {
          if (p[d] < m_aabb.min[d]) m_aabb.min[d] = p[d];
          if (p[d] > m_aabb.max[d]) m_aabb.max[d] = p[d];
        }
      }
    }
    m_dirty = false;
  }
};

} // namespace qpp

#endif // QPP_EXTENTS_OBS_H
