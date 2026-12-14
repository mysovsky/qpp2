// observer_test.cpp

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include <geom/geom.hpp>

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

using qpp::before_after;
using qpp::before;
using qpp::after;
using vec3 = qpp::vector3<double>;

struct recording_observer : qpp::geometry_observer<double> {
  struct event {
    std::string          kind;    // "added","inserted","changed","erased","shaded","reordered"
    before_after         phase;
    int                  at;      
    std::string          sym;
    vec3                 r;
    bool                 shadow  = false;
    std::vector<int>     order;
  };

  std::vector<event> events;

  void added(before_after s, const STRING_EX &a, const vec3 &r) override {
    events.push_back({"added", s, -1, a, r});
  }
  void inserted(int at, before_after s, const STRING_EX &a, const vec3 &r) override {
    events.push_back({"inserted", s, at, a, r});
  }
  void changed(int at, before_after s, const STRING_EX &a, const vec3 &r) override {
    events.push_back({"changed", s, at, a, r});
  }
  void erased(int at, before_after s) override {
    events.push_back({"erased", s, at, "", {}});
  }
  void shaded(int at, before_after s, bool sh) override {
    event e; e.kind = "shaded"; e.phase = s; e.at = at; e.shadow = sh;
    events.push_back(std::move(e));
  }
  void reordered(const std::vector<int> &ord, before_after s) override {
    event e; e.kind = "reordered"; e.phase = s; e.at = -1; e.order = ord;
    events.push_back(std::move(e));
  }

  void clear() { events.clear(); }

  int count(const std::string &kind, before_after phase) const {
    int n = 0;
    for (auto &e : events) if (e.kind == kind && e.phase == phase) ++n;
    return n;
  }
  int count(const std::string &kind) const {
    int n = 0;
    for (auto &e : events) if (e.kind == kind) ++n;
    return n;
  }

  const event &at_index(std::size_t i) const { return events.at(i); }
};

void test_add_notification() {
  qpp::geometry<double> g(0);
  recording_observer obs;
  g.add_observer(obs);

  g.add("H", 1.0, 2.0, 3.0);

  CHECK(obs.events.size() == 2);
  CHECK(obs.events[0].kind == "added" && obs.events[0].phase == before);
  CHECK(obs.events[1].kind == "added" && obs.events[1].phase == after);
  CHECK(obs.events[0].sym == "H");
  CHECK(obs.events[0].r == vec3(1.0, 2.0, 3.0));
  CHECK(obs.events[1].r == vec3(1.0, 2.0, 3.0));
  CHECK(g.nat() == 1);

  std::printf("[OK] test_add_notification\n");
}

void test_insert_notification() {
  qpp::geometry<double> g(0);
  g.add("H", 0.0, 0.0, 0.0);
  g.add("He", 2.0, 0.0, 0.0);

  recording_observer obs;
  g.add_observer(obs);

  g.insert(1, "Li", 1.0, 0.0, 0.0);

  CHECK(obs.count("inserted", before) == 1);
  CHECK(obs.count("inserted", after)  == 1);
  CHECK(obs.events[0].at == 1);
  CHECK(obs.events[0].sym == "Li");
  CHECK(g.nat() == 3);
  CHECK(g.atom(0) == "H");
  CHECK(g.atom(1) == "Li");
  CHECK(g.atom(2) == "He");

  std::printf("[OK] test_insert_notification\n");
}

void test_change_notification() {
  qpp::geometry<double> g(0);
  g.add("H", 1.0, 2.0, 3.0);  

  recording_observer obs;
  g.add_observer(obs);

  g.change(0, "N", vec3(4.0, 5.0, 6.0));

  CHECK(obs.events.size() == 2);
  CHECK(obs.events[0].kind == "changed" && obs.events[0].phase == before);
  CHECK(obs.events[1].kind == "changed" && obs.events[1].phase == after);

  // before 
  CHECK_MSG(obs.events[0].sym == "H",
            "before phase must report OLD symbol");
  CHECK_MSG(obs.events[0].r == vec3(1.0, 2.0, 3.0),
            "before phase must report OLD coordinates");

  // after 
  CHECK_MSG(obs.events[1].sym == "N",
            "after phase must report NEW symbol");
  CHECK_MSG(obs.events[1].r == vec3(4.0, 5.0, 6.0),
            "after phase must report NEW coordinates");

  CHECK(g.atom(0) == "N");
  CHECK(g.coord(0) == vec3(4.0, 5.0, 6.0));

  std::printf("[OK] test_change_notification\n");
}

void test_change_pos_notification() {
  qpp::geometry<double> g(0);
  g.add("H", 0.0, 0.0, 0.0);

  recording_observer obs;
  g.add_observer(obs);

  g.change_pos(0, vec3(10.0, 0.0, 0.0));

  CHECK(obs.count("changed", before) == 1);
  CHECK(obs.count("changed", after)  == 1);
  CHECK(obs.events[0].sym == "H");
  CHECK(obs.events[1].sym == "H");
  CHECK(obs.events[0].r == vec3(0.0, 0.0, 0.0));
  CHECK(obs.events[1].r == vec3(10.0, 0.0, 0.0));
  CHECK(g.coord(0) == vec3(10.0, 0.0, 0.0));

  std::printf("[OK] test_change_pos_notification\n");
}

void test_erase_notification() {
  qpp::geometry<double> g(0);
  g.add("H", 1.0, 0.0, 0.0);
  g.add("He", 2.0, 0.0, 0.0);

  recording_observer obs;
  g.add_observer(obs);

  g.erase(0);

  CHECK(obs.count("erased", before) == 1);
  CHECK(obs.count("erased", after)  == 1);
  CHECK(obs.events[0].at == 0);
  CHECK(obs.events[1].at == 0);
  CHECK(g.nat() == 1);
  CHECK(g.atom(0) == "He");

  std::printf("[OK] test_erase_notification\n");
}

void test_shadow_notification() {
  qpp::geometry<double> g(0);
  g.add("H", 0.0, 0.0, 0.0);

  recording_observer obs;
  g.add_observer(obs);

  g.shadow(0, true);

  CHECK(obs.count("shaded", before) == 1);
  CHECK(obs.count("shaded", after)  == 1);
  CHECK(obs.events[0].shadow == true);
  CHECK(obs.events[1].shadow == true);
  CHECK(g.shadow(0) == true);

  std::printf("[OK] test_shadow_notification\n");
}

void test_reorder_notification() {
  qpp::geometry<double> g(0);
  g.add("H",  0.0, 0.0, 0.0);
  g.add("He", 1.0, 0.0, 0.0);
  g.add("Li", 2.0, 0.0, 0.0);

  recording_observer obs;
  g.add_observer(obs);

  std::vector<int> ord = {2, 1, 0};
  g.reorder(ord);

  CHECK(obs.count("reordered", before) == 1);
  CHECK(obs.count("reordered", after)  == 1);
  CHECK(obs.events[0].order == ord);
  CHECK(obs.events[1].order == ord);

  CHECK(g.atom(0) == "Li");
  CHECK(g.atom(1) == "He");
  CHECK(g.atom(2) == "H");

  std::printf("[OK] test_reorder_notification\n");
}

void test_remove_observer() {
  qpp::geometry<double> g(0);
  recording_observer obs;
  g.add_observer(obs);

  g.add("H", 0.0, 0.0, 0.0);
  CHECK(obs.count("added") == 2);

  g.remove_observer(obs);
  obs.clear();
  g.add("He", 1.0, 0.0, 0.0);

  CHECK_MSG(obs.events.empty(),
            "removed observer must not receive further events");

  std::printf("[OK] test_remove_observer\n");
}

void test_multiple_observers() {
  qpp::geometry<double> g(0);
  recording_observer obs1, obs2;
  g.add_observer(obs1);
  g.add_observer(obs2);

  g.add("H", 0.0, 0.0, 0.0);

  CHECK(obs1.count("added") == 2);
  CHECK(obs2.count("added") == 2);

  std::printf("[OK] test_multiple_observers\n");
}

void test_typetable_change() {
  qpp::geometry<double> g(0);
  g.build_typetable();
  g._typetable->set_auto_update(true);

  g.add("H", 0.0, 0.0, 0.0);

  const int h_type = g._typetable->type_of_atom("H");
  CHECK(h_type >= 0);
  CHECK(g._typetable->type(0) == h_type);

  g.change(0, "N", vec3(0.0, 0.0, 0.0));

  const int n_type = g._typetable->type_of_atom("N");
  CHECK_MSG(n_type >= 0, "N type must be defined after change");
  CHECK_MSG(n_type != h_type, "N and H must be different types");
  CHECK_MSG(g._typetable->type(0) == n_type,
            "type(0) must reflect the NEW symbol after change");

  std::printf("[OK] test_typetable_change\n");
}

void test_typetable_erase() {
  qpp::geometry<double> g(0);
  g.build_typetable();
  g._typetable->set_auto_update(true);

  g.add("H",  0.0, 0.0, 0.0);
  g.add("He", 1.0, 0.0, 0.0);
  g.add("Li", 2.0, 0.0, 0.0);

  const int he_type = g._typetable->type_of_atom("He");
  const int li_type = g._typetable->type_of_atom("Li");
  CHECK(g._typetable->type(1) == he_type);
  CHECK(g._typetable->type(2) == li_type);

  g.erase(0);

  CHECK(g.nat() == 2);
  CHECK(g.atom(0) == "He");
  CHECK(g.atom(1) == "Li");
  CHECK_MSG(g._typetable->type(0) == he_type,
            "He type index must shift to position 0 after erasing H");
  CHECK_MSG(g._typetable->type(1) == li_type,
            "Li type index must shift to position 1 after erasing H");

  std::printf("[OK] test_typetable_erase\n");
}

void test_copy_independence() {
  qpp::geometry<double> g1(0);
  g1.build_typetable();
  g1._typetable->set_auto_update(true);
  g1.add("H", 0.0, 0.0, 0.0);

  recording_observer obs1;
  g1.add_observer(obs1);

  qpp::geometry<double> g2(g1);

  CHECK(g2._typetable != g1._typetable);
  CHECK(g2._typetable->n_types() == 1);
  CHECK(g2._typetable->type(0) == g1._typetable->type(0));

  g2.add("O", 1.0, 0.0, 0.0);
  CHECK(g2._typetable->type_of_atom("O") >= 0);
  CHECK_MSG(g1._typetable->type_of_atom("O") == -1,
            "g1 typetable must NOT be affected by g2.add");

  CHECK_MSG(obs1.count("added") == 0,
            "g1's observer must NOT see g2's add");

  g1.add("N", 2.0, 0.0, 0.0);
  CHECK(g1._typetable->type_of_atom("N") >= 0);
  CHECK_MSG(g2._typetable->type_of_atom("N") == -1,
            "g2 typetable must NOT be affected by g1.add");

  CHECK(g1.name == g2.name);

  std::printf("[OK] test_copy_independence\n");
}

void test_copy_state_flags() {
  qpp::geometry<double> g1(0);
  g1.build_typetable();
  g1._typetable->auto_symmetrize            = true;
  g1._typetable->default_symmetrize_radius  = 0.25;
  g1._typetable->set_auto_update(true);

  qpp::geometry<double> g2(g1);

  CHECK(g2._typetable->auto_symmetrize           == true);
  CHECK(g2._typetable->default_symmetrize_radius == 0.25);
  CHECK(g2._typetable->auto_update               == true);

  std::printf("[OK] test_copy_state_flags\n");
}

void test_has_observers_flag() {
  qpp::geometry<double> g(0);
  recording_observer obs;

  CHECK(g.n_observers() == 0);

  g.add_observer(obs);
  CHECK(g.n_observers() == 1);

  g.remove_observer(obs);
  CHECK(g.n_observers() == 0);

  std::printf("[OK] test_has_observers_flag\n");
}

void test_set_observer_nullptr() {
  qpp::geometry<double> g(0);
  recording_observer obs;
  g.add_observer(obs);

  bool threw = false;
  try {
    g.set_observer(0, nullptr);
  } catch (const std::invalid_argument &) {
    threw = true;
  }
  CHECK_MSG(threw, "set_observer(0, nullptr) must throw std::invalid_argument");

  std::printf("[OK] test_set_observer_nullptr\n");
}

} // namespace

int main() {
  std::printf("=== qpp geometry observer tests ===\n");

  test_add_notification();
  test_insert_notification();
  test_change_notification();
  test_change_pos_notification();
  test_erase_notification();
  test_shadow_notification();
  test_reorder_notification();
  test_remove_observer();
  test_multiple_observers();
  test_typetable_change();
  test_typetable_erase();
  test_copy_independence();
  test_copy_state_flags();
  test_has_observers_flag();
  test_set_observer_nullptr();

  std::printf("\nAll %d observer tests PASSED\n", 15);
  return 0;
}
