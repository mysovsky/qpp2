// extents_observer_test.cpp
//
// Standalone test for qpp::extents_observer_t.
// Requires only qpp headers + Eigen + link with qpp static library.
//
// Build:
//   cmake .. --target extents_observer_test -j{your procs}
// Run:
//   ./bin/extents_observer_test

#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#include <geom/geom.hpp>
#include <geom/extents_observer.hpp>

#define CHECK(cond)                                                            \
  do {                                                                         \
    if (!(cond)) {                                                             \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond);\
      std::exit(1);                                                            \
    }                                                                          \
  } while (0)

#define CHECK_MSG(cond, msg)                                                   \
  do {                                                                         \
    if (!(cond)) {                                                             \
      std::fprintf(stderr, "FAILED at %s:%d: %s (%s)\n",                        \
                   __FILE__, __LINE__, #cond, msg);                            \
      std::exit(1);                                                            \
    }                                                                          \
  } while (0)

namespace {

using vec3 = qpp::vector3<double>;

// 1. added extends AABB
void test_extents_add() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 1.0, 2.0, 3.0);
  g.add("H", -1.0, -2.0, -3.0);

  CHECK(obs.has_data());
  const auto &bb = obs.get_aabb();
  CHECK(bb.min == vec3(-1.0, -2.0, -3.0));
  CHECK(bb.max == vec3( 1.0,  2.0,  3.0));

  std::printf("[OK] test_extents_add\n");
}

// 2. Fast-path: added after get_aabb() extends incrementally
void test_extents_add_fast_path() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 0.0, 0.0, 0.0);
  obs.get_aabb();  // force compute → m_dirty=false

  CHECK(!obs.is_dirty());

  g.add("H", 5.0, 5.0, 5.0);
  CHECK_MSG(!obs.is_dirty(),
            "added on clean observer must take fast path, not mark dirty");
  CHECK(obs.get_aabb().max == vec3(5.0, 5.0, 5.0));
  CHECK(obs.get_aabb().min == vec3(0.0, 0.0, 0.0));

  std::printf("[OK] test_extents_add_fast_path\n");
}

// 3. changed that moves atom inward MUST shrink AABB
void test_extents_change_shrink() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 0.0, 0.0, 0.0);
  g.add("H", 10.0, 0.0, 0.0);

  obs.get_aabb();
  CHECK(obs.get_aabb().max == vec3(10.0, 0.0, 0.0));

  // Move extreme atom inward
  g.change_pos(1, vec3(5.0, 0.0, 0.0));
  CHECK(obs.is_dirty());

  const auto &bb = obs.get_aabb();
  CHECK_MSG(bb.max == vec3(5.0, 0.0, 0.0),
            "AABB must shrink when extreme atom moves inward");
  CHECK(bb.min == vec3(0.0, 0.0, 0.0));

  std::printf("[OK] test_extents_change_shrink\n");
}

// 4. erase of extreme atom MUST shrink AABB
void test_extents_erase_shrink() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H",  0.0, 0.0, 0.0);
  g.add("H", 10.0, 0.0, 0.0);
  g.add("H", -5.0, 0.0, 0.0);

  obs.get_aabb();
  CHECK(obs.get_aabb().min == vec3(-5.0, 0.0, 0.0));
  CHECK(obs.get_aabb().max == vec3(10.0, 0.0, 0.0));

  g.erase(1);  // remove atom at +10
  CHECK(obs.is_dirty());

  const auto &bb = obs.get_aabb();
  CHECK_MSG(bb.min == vec3(-5.0, 0.0, 0.0),
            "min must be unchanged (atom at -5 still present)");
  CHECK_MSG(bb.max == vec3(0.0, 0.0, 0.0),
            "max must shrink to 0 (next extreme after +10 erased)");

  std::printf("[OK] test_extents_erase_shrink\n");
}

// 5. Shadowed atom excluded from AABB (default exclude_shadowed=true)
void test_extents_shadow_exclude() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);
  CHECK(obs.exclude_shadowed == true);  // default

  g.add("H", 0.0, 0.0, 0.0);
  g.add("H", 10.0, 0.0, 0.0);

  obs.get_aabb();
  CHECK(obs.get_aabb().max == vec3(10.0, 0.0, 0.0));

  g.shadow(1, true);  // hide extreme atom
  CHECK(obs.is_dirty());
  CHECK_MSG(obs.get_aabb().max == vec3(0.0, 0.0, 0.0),
            "shadowed atom must be excluded from AABB");

  g.shadow(1, false);  // unhide
  CHECK(obs.is_dirty());
  CHECK_MSG(obs.get_aabb().max == vec3(10.0, 0.0, 0.0),
            "unshadowed atom must be re-included in AABB");

  std::printf("[OK] test_extents_shadow_exclude\n");
}

// 6. exclude_shadowed=false includes shadowed atoms
void test_extents_shadow_include() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);
  obs.exclude_shadowed = false;

  g.add("H", 0.0, 0.0, 0.0);
  g.add("H", 10.0, 0.0, 0.0);

  obs.get_aabb();

  g.shadow(1, true);  // does not matter when exclude_shadowed=false
  const auto &bb = obs.get_aabb();
  CHECK(bb.max == vec3(10.0, 0.0, 0.0));

  std::printf("[OK] test_extents_shadow_include\n");
}

// 7. Empty geometry → has_data() == false
void test_extents_empty() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  CHECK(!obs.has_data());
  obs.get_aabb();  // does not crash

  std::printf("[OK] test_extents_empty\n");
}

// 8. All atoms shadowed → has_data() == false
void test_extents_all_shadowed() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 0.0, 0.0, 0.0);
  g.add("H", 10.0, 0.0, 0.0);
  g.shadow(0, true);
  g.shadow(1, true);

  CHECK_MSG(!obs.has_data(),
            "all-shadowed geometry must report no visible data");

  std::printf("[OK] test_extents_all_shadowed\n");
}

// 9. inserted (middle) takes fast path if not dirty
void test_extents_insert_fast_path() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 0.0, 0.0, 0.0);
  g.add("H", 10.0, 0.0, 0.0);
  obs.get_aabb();

  CHECK(!obs.is_dirty());

  g.insert(1, "H", 20.0, 0.0, 0.0);
  CHECK(!obs.is_dirty());
  CHECK(obs.get_aabb().max == vec3(20.0, 0.0, 0.0));

  std::printf("[OK] test_extents_insert_fast_path\n");
}

// 10. Destructor removes observer from geometry
void test_extents_destructor_dereg() {
  qpp::geometry<double> g(0);
  CHECK(g.n_observers() == 0);
  {
    qpp::extents_observer_t<double> obs(g);
    CHECK(g.n_observers() == 1);
  }
  CHECK(g.n_observers() == 0);

  std::printf("[OK] test_extents_destructor_dereg\n");
}

// 11. Mark dirty → next get_aabb() recomputes
void test_extents_mark_dirty() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 0.0, 0.0, 0.0);
  obs.get_aabb();
  CHECK(!obs.is_dirty());

  obs.mark_dirty();
  CHECK(obs.is_dirty());
  obs.get_aabb();
  CHECK(!obs.is_dirty());

  std::printf("[OK] test_extents_mark_dirty\n");
}

// 12. Reorder does not dirty AABB (positions unchanged)
void test_extents_reorder_no_dirty() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 0.0, 0.0, 0.0);
  g.add("He", 10.0, 0.0, 0.0);
  obs.get_aabb();
  CHECK(!obs.is_dirty());

  std::vector<int> ord = {1, 0};
  g.reorder(ord);
  CHECK_MSG(!obs.is_dirty(),
            "reorder must not dirty AABB (positions unchanged)");

  std::printf("[OK] test_extents_reorder_no_dirty\n");
}

// 13. apply_shift: clean cache → O(1) shift; dirty → no-op
void test_extents_apply_shift() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 0.0, 0.0, 0.0);
  g.add("H", 10.0, 0.0, 0.0);
  obs.get_aabb();  // clean: min={0,0,0}, max={10,0,0}

  // Simulate bulk shift: direct coord mutation (like geom_view::shift).
  // Observers are NOT notified → dirty stays false.
  const vec3 shift(1.0, 2.0, 3.0);
  for (int i = 0; i < g.nat(); ++i)
    g.coord(i) = g.coord(i) + shift;

  obs.apply_shift(shift);
  CHECK_MSG(!obs.is_dirty(),
            "apply_shift on clean cache must preserve dirty=false");

  const auto &bb = obs.get_aabb();
  CHECK(bb.min == vec3(1.0, 2.0, 3.0));
  CHECK(bb.max == vec3(11.0, 2.0, 3.0));

  std::printf("[OK] test_extents_apply_shift\n");
}

// 14. apply_shift on dirty cache → no-op (recompute will see shifted coords)
void test_extents_apply_shift_dirty_noop() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 0.0, 0.0, 0.0);
  g.add("H", 10.0, 0.0, 0.0);
  CHECK(obs.is_dirty());  // never called get_aabb()

  const vec3 shift(1.0, 2.0, 3.0);
  for (int i = 0; i < g.nat(); ++i)
    g.coord(i) = g.coord(i) + shift;

  obs.apply_shift(shift);  // dirty → must be no-op
  CHECK_MSG(obs.is_dirty(),
            "apply_shift on dirty cache must not un-dirty");

  const auto &bb = obs.get_aabb();  // recompute on already-shifted coords
  CHECK(bb.min == vec3(1.0, 2.0, 3.0));
  CHECK(bb.max == vec3(11.0, 2.0, 3.0));

  std::printf("[OK] test_extents_apply_shift_dirty_noop\n");
}

// 15. apply_shift on empty observer → no crash, no effect
void test_extents_apply_shift_empty() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  CHECK(!obs.has_data());   // empty
  obs.apply_shift(vec3(1.0, 2.0, 3.0));   // has_data=false → no-op
  CHECK(!obs.has_data());

  std::printf("[OK] test_extents_apply_shift_empty\n");
}

// 16. rebind to a different geometry: dereg old, reg new, dirty, correct box
void test_extents_rebind() {
  qpp::geometry<double> g1(0);
  qpp::geometry<double> g2(0);
  g1.add("H",  0.0, 0.0, 0.0);
  g2.add("He", 5.0, 5.0, 5.0);

  qpp::extents_observer_t<double> obs(g1);
  CHECK(g1.n_observers() == 1);
  CHECK(g2.n_observers() == 0);

  obs.get_aabb();  // clean on g1
  CHECK(obs.get_aabb().min == vec3(0.0, 0.0, 0.0));

  obs.rebind(g2);
  CHECK(g1.n_observers() == 0);
  CHECK(g2.n_observers() == 1);
  CHECK(obs.is_dirty());

  const auto &bb = obs.get_aabb();  // recompute on g2
  CHECK(bb.min == vec3(5.0, 5.0, 5.0));
  CHECK(bb.max == vec3(5.0, 5.0, 5.0));

  // Old geometry must not affect observer anymore
  g1.add("H", 100.0, 100.0, 100.0);
  CHECK_MSG(!obs.is_dirty(),
            "after rebind, mutations to old geometry must not notify observer");

  // New geometry must notify: fast path extends cache in-place
  g2.add("He", 15.0, 5.0, 5.0);
  CHECK_MSG(!obs.is_dirty(),
            "fast path: g2.add on clean cache must not mark dirty");
  CHECK_MSG(obs.get_aabb().max[0] == 15.0,
            "g2 mutation must extend observer's cached AABB");
  std::printf("[OK] test_extents_rebind\n");
}

// 17. rebind to the same geometry → idempotent no-op
void test_extents_rebind_same_noop() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);
  g.add("H", 0.0, 0.0, 0.0);
  obs.get_aabb();  // clean
  CHECK(!obs.is_dirty());

  obs.rebind(g);  // same → no-op
  CHECK_MSG(!obs.is_dirty(),
            "rebind to same geometry must be a no-op (dirty preserved)");
  CHECK(g.n_observers() == 1);

  std::printf("[OK] test_extents_rebind_same_noop\n");
}

// 18. erase all atoms after non-empty → has_data() == false
void test_extents_erase_all_becomes_empty() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);

  g.add("H", 0.0, 0.0, 0.0);
  g.add("H", 10.0, 0.0, 0.0);
  obs.get_aabb();
  CHECK(obs.has_data());

  g.erase(0);
  g.erase(0);  // now erasing the only remaining atom

  CHECK_MSG(!obs.has_data(),
            "after erasing all atoms, has_data() must be false");

  std::printf("[OK] test_extents_erase_all_becomes_empty\n");
}

// 19. Random ops: cached AABB must always match fresh recompute
void test_extents_random_ops_consistency() {
  qpp::geometry<double> g(0);
  qpp::extents_observer_t<double> obs(g);
  std::mt19937 rng(0xC0FFEE);
  std::uniform_real_distribution<double> coord(-20.0, 20.0);
  std::uniform_int_distribution<int> op_dist(0, 5);

  for (int step = 0; step < 500; ++step) {
    const int nat = g.nat();
    int op = op_dist(rng);
    if (op == 0 || nat == 0)
      g.add("H", coord(rng), coord(rng), coord(rng));
    else if (op == 1 && nat > 0)
      g.erase(static_cast<int>(rng() % nat));
    else if (op == 2 && nat > 0)
      g.change_pos(static_cast<int>(rng() % nat),
                   {coord(rng), coord(rng), coord(rng)});
    else if (op == 3 && nat > 0) {
      int at = static_cast<int>(rng() % nat);
      g.shadow(at, !g.shadow(at));
    } else if (op == 4)
      g.insert(static_cast<int>(rng() % (nat + 1)), "H",
               coord(rng), coord(rng), coord(rng));
    else
      obs.mark_dirty();

    const auto cached_min = obs.get_aabb().min;
    const auto cached_max = obs.get_aabb().max;
    obs.mark_dirty();
    const auto fresh_min = obs.get_aabb().min;
    const auto fresh_max = obs.get_aabb().max;

    if (!cached_min.isApprox(fresh_min, 1e-9) ||
        !cached_max.isApprox(fresh_max, 1e-9)) {
      std::fprintf(stderr,
        "step=%d op=%d nat=%d\n"
        "  cached=(%f,%f,%f)-(%f,%f,%f)\n"
        "  fresh =(%f,%f,%f)-(%f,%f,%f)\n",
        step, op, nat,
        cached_min[0], cached_min[1], cached_min[2],
        cached_max[0], cached_max[1], cached_max[2],
        fresh_min[0],  fresh_min[1],  fresh_min[2],
        fresh_max[0],  fresh_max[1],  fresh_max[2]);
      std::exit(1);
    }
  }
  std::printf("[OK] test_extents_random_ops_consistency\n");
}

} // namespace

int main() {
  std::printf("=== qpp extents_observer tests ===\n");

  test_extents_add();
  test_extents_add_fast_path();
  test_extents_change_shrink();
  test_extents_erase_shrink();
  test_extents_shadow_exclude();
  test_extents_shadow_include();
  test_extents_empty();
  test_extents_all_shadowed();
  test_extents_insert_fast_path();
  test_extents_destructor_dereg();
  test_extents_mark_dirty();
  test_extents_reorder_no_dirty();
  test_extents_apply_shift();
  test_extents_apply_shift_dirty_noop();
  test_extents_apply_shift_empty();
  test_extents_rebind();
  test_extents_rebind_same_noop();
  test_extents_erase_all_becomes_empty();
  test_extents_random_ops_consistency();

  std::printf("\n=== All %d extents tests PASSED ===\n", 19);
  return 0;
}
