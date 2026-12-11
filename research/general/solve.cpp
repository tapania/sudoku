// Research solver for square-box Sudoku. One flat board per line.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Clock = chrono::steady_clock;
using Mask = uint64_t;
const string symbols = "123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ0";
int first(Mask m) {
    return __builtin_ctzll(m);
}
int degree(Mask m) {
    return __builtin_popcountll(m);
}
Mask bit(int k) {
    return Mask(1) << k;
}

struct Edge {
    int group, pos;
};
struct Lock {
    Mask inside;
    int target;
    Mask keep;
};

struct Solver {
    int n = 1, s, cells, groups;
    vector<Mask> live;
    vector<array<Edge, 4>> links;
    vector<int> at;
    vector<array<Lock, 2>> locks;
    vector<int> trail, pending;
    vector<string> solutions;
    long long nodes = 0, conflicts = 0;
    // Bit 0 enables locked candidates. Bit 1 resolves earlier peer
    // eliminations to the positive assignment responsible for all of them.
    int mode;
    Clock::time_point deadline;
    bool stopped = false;

    int candidate(int g, int k) const { return at[g * s + k]; }

    bool init(const string &grid) {
        while (n <= 6 && n * n * n * n < int(grid.size()))
            ++n;
        s = n * n;
        cells = s * s;
        groups = 4 * cells;
        if (n > 6 || cells != int(grid.size()))
            throw runtime_error("invalid length");
        vector<Mask> used(3 * s);
        vector<Mask> clues(cells);
        for (int i = 0; i < cells; ++i) {
            if (grid[i] == '.')
                continue;
            auto k = symbols.find(grid[i]);
            if (k >= size_t(s))
                throw runtime_error("invalid symbol");
            clues[i] = bit(k);
        }
        for (int i = 0; i < cells; ++i) {
            int r = i / s, c = i % s, b = r / n * n + c / n;
            for (int j : {r, s + c, 2 * s + b}) {
                if (used[j] & clues[i])
                    return false;
                used[j] |= clues[i];
            }
        }
        at.resize(groups * s);
        live.resize(groups);
        if (mode & 1)
            locks.resize(3 * cells * s);
        Mask line = bit(n) - 1, stripe = (bit(s) - 1) / line;
        for (int i = 0; i < cells; ++i) {
            int r = i / s, c = i % s, b = r / n * n + c / n, p = r % n * n + c % n;
            Mask ds =
                clues[i] ? clues[i] : (bit(s) - 1) & ~(used[r] | used[s + c] | used[2 * s + b]);
            for (; ds; ds &= ds - 1) {
                int d = first(ds), row = (s + r) * s + d, col = (2 * s + c) * s + d,
                    box = (3 * s + b) * s + d;
                int id = links.size();
                links.push_back({{{i, d}, {row, c}, {col, r}, {box, p}}});
                for (auto [g, k] : links.back()) {
                    live[g] |= bit(k);
                    at[g * s + k] = id;
                }
                if (!(mode & 1))
                    continue;
                Mask x = line << (c / n * n), y = line << (r / n * n);
                Mask h = line << (r % n * n), v = stripe << (c % n);
                locks[(row - cells) * s + c][0] = {x, box, h};
                locks[(col - cells) * s + r][0] = {y, box, v};
                locks[(box - cells) * s + p] = {Lock{h, row, x}, Lock{v, col, y}};
            }
        }
        for (int g = 0; g < groups; ++g) {
            if (!live[g])
                return false;
            if (degree(live[g]) == 1 || ((mode & 1) && g >= cells && degree(live[g]) <= n))
                pending.push_back(g);
        }
        return true;
    }

    // A reason denotes a disjunction. Removing the alternatives outside
    // "keep" justifies eliminating a placement incompatible with all of keep.
    struct Reason {
        int source;
        Mask keep;
    };
    vector<Mask> initial;
    vector<vector<int>> clauses, watch;
    vector<Reason> reasons;
    vector<int> level, marks, seen;
    vector<double> activity;
    double increment = 1;
    int head = 0;
    Reason conflict{};
    // Literals denote *events*: v removes a candidate and v+vars selects
    // it. Each learned nogood forbids all its events occurring together.
    int vars, extra = -1;
    int flip(int id) const { return id < vars ? id + vars : id - vars; }
    void setup() {
        vars = links.size();
        initial = live;
        watch.resize(2 * links.size());
        reasons.resize(2 * links.size());
        level.resize(2 * links.size(), -1);
        seen.resize(2 * links.size());
        activity.resize(vars);
        pos.resize(vars, -1);
        for (int v = 0; v < vars; ++v) {
            for (auto [g, k] : links[v])
                activity[v] += 1.0 / degree(live[g]);
            raise(v);
        }
    }

    bool erase(int id, Reason reason) {
        if (level[id + vars] >= 0) {
            conflict = reason;
            extra = id + vars;
            return false;
        }
        trail.push_back(id);
        level[id] = marks.size();
        reasons[id] = reason;
        bool ok = true;
        for (auto [g, k] : links[id]) {
            Mask a = live[g] ^= bit(k);
            if (!a) {
                conflict = {g, 0};
                ok = false;
            } else if (!(a & (a - 1)) || ((mode & 1) && g >= cells && degree(a) <= n))
                pending.push_back(g);
        }
        return ok;
    }

    bool restrict_to(int g, Mask keep, Reason reason) {
        for (Mask a = live[g] & ~keep; a; a &= a - 1)
            if (!erase(candidate(g, first(a)), reason))
                return false;
        return true;
    }

    bool assert_literal(int lit, Reason reason) {
        assert(level[flip(lit)] < 0);
        if (level[lit] >= 0)
            return true;
        if (lit < vars)
            return erase(lit, reason);
        int id = lit - vars;
        trail.push_back(lit);
        level[lit] = marks.size();
        reasons[lit] = reason;
        reason = {groups + lit, 0};
        for (auto [g, k] : links[id])
            if (!restrict_to(g, bit(k), reason))
                return false;
        return true;
    }

    // Watch two events not yet known to hold. The last event of a
    // nearly violated nogood must be prevented by asserting its opposite.
    bool update(int id) {
        auto &ws = watch[id];
        for (size_t j = 0; j < ws.size();) {
            int index = ws[j];
            auto &c = clauses[index];
            if (c[0] == id)
                swap(c[0], c[1]);
            if (level[flip(c[0])] >= 0) {
                ++j;
                continue;
            }
            size_t k = 2;
            while (k < c.size() && level[c[k]] >= 0)
                ++k;
            if (k < c.size()) {
                swap(c[k], c[1]);
                watch[c[1]].push_back(index);
                ws[j] = ws.back();
                ws.pop_back();
            } else {
                last[index] = conflicts;
                if (level[c[0]] >= 0) {
                    conflict = {~index, 0};
                    return false;
                }
                if (!assert_literal(flip(c[0]), {~index, Mask(c[0] + 1)}))
                    return false;
                ++j;
            }
        }
        return true;
    }

    bool propagate() {
        for (;;) {
            if (pending.empty()) {
                if (head == int(trail.size()))
                    return true;
                if (!update(trail[head++]))
                    return false;
                continue;
            }
            int g = pending.back();
            pending.pop_back();
            Mask a = live[g];
            int k = first(a);
            if (!(a & (a - 1))) {
                if (!assert_literal(candidate(g, k) + vars, {g, a}))
                    return false;
            } else {
                for (auto [inside, target, keep] : locks[(g - cells) * s + k])
                    if (!(a & ~inside) && !restrict_to(target, keep, {g, inside}))
                        return false;
            }
        }
    }

    void backtrack(int depth) {
        pending.clear();
        if (depth < int(marks.size())) {
            while (int(trail.size()) > marks[depth]) {
                int id = trail.back();
                if (id < vars)
                    for (auto [g, k] : links[id])
                        live[g] |= bit(k);

                level[id] = -1;
                int v = id < vars ? id : id - vars;
                if (pos[v] < 0)
                    raise(v);
                trail.pop_back();
            }
            marks.resize(depth);
        }
        head = trail.size();
    }

    // Sources are native groups, groups+literal for a selected peer,
    // or ~index for a learned nogood (keep encodes the implied event's
    // opposite plus one, or zero when reporting a conflict).
    template <class F> void explain(Reason reason, F add) {
        auto [g, keep] = reason;
        if (g >= groups)
            add(g - groups);
        else if (g >= 0) {
            for (Mask a = initial[g] & ~keep; a; a &= a - 1)
                add(candidate(g, first(a)));
        } else {
            for (int id : clauses[~g])
                if (Mask(id + 1) != keep)
                    add(id);
        }
    }

    bool redundant(int id, int &fuel) {
        if (seen[id] == conflicts || !level[id])
            return true;
        if (--fuel < 0 || trail[marks[level[id] - 1]] == id)
            return false;
        bool ok = true;
        explain(reasons[id], [&](int other) {
            if (ok && !redundant(other, fuel))
                ok = false;
        });
        if (ok)
            seen[id] = conflicts;
        return ok;
    }

    // Resolve backward to the first unique implication point. Resolving
    // a lower-level deletion to its selecting peer preserves its level,
    // so the single current-level event still determines the backjump.
    bool learn() {
        ++conflicts;
        vector<int> learnt(1);
        int open = 0, depth = marks.size(), jump = 0;
        auto add = [&](int id) {
            assert(level[id] >= 0);
            if (mode >= 2 && level[id] && level[id] < depth && reasons[id].source >= groups)
                id = reasons[id].source - groups;
            if (!level[id] || seen[id] == conflicts)
                return;
            seen[id] = conflicts;
            int v = id < vars ? id : id - vars;
            activity[v] += increment;
            if (pos[v] >= 0)
                raise(v);
            if (level[id] == depth)
                ++open;
            else {
                learnt.push_back(id);
                if (level[id] > jump) {
                    jump = level[id];
                    swap(learnt[1], learnt.back());
                }
            }
        };
        explain(conflict, add);
        if (extra >= 0) {
            add(extra);
            extra = -1;
        }
        assert(open > 0);
        int cursor = trail.size();
        for (;;) {
            while (seen[trail[--cursor]] != conflicts) {
            }
            int id = trail[cursor];
            if (--open == 0) {
                learnt[0] = id;
                break;
            }
            explain(reasons[id], add);
        }
        {
            int fuel = 1000;
            size_t j = 1;
            jump = 0;
            for (size_t i = 1; i < learnt.size(); ++i) {
                int x = learnt[i];
                seen[x] = 0;
                bool drop = redundant(x, fuel);
                seen[x] = conflicts;
                if (drop)
                    continue;
                learnt[j++] = x;
                if (level[x] > jump) {
                    jump = level[x];
                    swap(learnt[1], learnt[j - 1]);
                }
            }
            learnt.resize(j);
        }
        total += learnt.size();
        increment *= 1.05;
        if (increment > 1e90) {
            for (double &v : activity)
                v *= 1e-90;
            increment *= 1e-90;
        }
        backtrack(jump);
        int id = learnt[0], index = clauses.size();
        if (learnt.size() > 1) {
            watch[id].push_back(index);
            watch[learnt[1]].push_back(index);
        }
        last.push_back(conflicts);
        clauses.push_back(std::move(learnt));
        return assert_literal(flip(id), {~index, Mask(id + 1)});
    }

    long long total = 0;
    // Keep an indexed max heap of active candidates. Assigned entries are
    // removed lazily and reinserted on undo.
    vector<int> heap, pos;
    bool higher(int a, int b) const {
        return activity[a] > activity[b] || (activity[a] == activity[b] && a < b);
    }
    void raise(int v) {
        int i = pos[v];
        if (i < 0) {
            i = heap.size();
            heap.push_back(v);
        }
        while (i && higher(v, heap[(i - 1) / 2])) {
            heap[i] = heap[(i - 1) / 2];
            pos[heap[i]] = i;
            i = (i - 1) / 2;
        }
        heap[i] = v;
        pos[v] = i;
    }
    int choose() {
        while (!heap.empty()) {
            int v = heap[0];
            if (level[v] < 0 && level[v + vars] < 0)
                return v;
            pos[v] = -1;
            int x = heap.back(), i = 0;
            heap.pop_back();
            if (heap.empty())
                break;
            while (2 * i + 1 < int(heap.size())) {
                int j = 2 * i + 1;
                if (j + 1 < int(heap.size()) && higher(heap[j + 1], heap[j]))
                    ++j;
                if (!higher(heap[j], x))
                    break;
                heap[i] = heap[j];
                pos[heap[i]] = i;
                i = j;
            }
            heap[i] = x;
            pos[x] = i;
        }
        return -1;
    }
    // At root no live non-root reasons reference the clause array. Preserve
    // both watched positions and the clause excluding the first witness.
    vector<int> last;
    int blockIndex = -1;
    void prune() {
        for (auto &ws : watch)
            ws.clear();
        int out = 0;
        for (int i = 0; i < int(clauses.size()); ++i) {
            if (i == blockIndex)
                blockIndex = out;
            else if (clauses[i].size() > 6 && last[i] + 3000 < conflicts)
                continue;
            if (i != out)
                clauses[out] = std::move(clauses[i]);
            last[out] = last[i];
            const auto &c = clauses[out];
            if (c.size() > 1) {
                watch[c[0]].push_back(out);
                watch[c[1]].push_back(out);
            }
            ++out;
        }
        clauses.resize(out);
        last.resize(out);
    }
    void search() {
        setup();
        int nextRestart = 128, nextPrune = 6000;
        bool ok = true;
        while (true) {
            if ((nodes++ & 31) == 0 && Clock::now() >= deadline) {
                stopped = true;
                return;
            }
            if (!ok || !propagate()) {
                if (marks.empty())
                    return;
                ok = learn();
                continue;
            }
            if (conflicts >= nextRestart && !marks.empty()) {
                backtrack(0);
                nextRestart = conflicts + 128;
                if (conflicts >= nextPrune) {
                    prune();
                    nextPrune = conflicts + 3000;
                }
            }
            int id = choose();
            if (id < 0) {
                string model(cells, '.');
                vector<int> block;
                for (int i = 0; i < cells; ++i) {
                    model[i] = symbols[first(live[i])];
                    int selected = candidate(i, first(live[i])) + vars;
                    if (level[selected] > 0)
                        block.push_back(selected);
                }
                solutions.push_back(model);
                if (block.empty() || solutions.size() == 2)
                    return;
                backtrack(0);
                int index = clauses.size();
                if (block.size() == 1)
                    ok = assert_literal(flip(block[0]), {~index, Mask(block[0] + 1)});
                else {
                    watch[block[0]].push_back(index);
                    watch[block[1]].push_back(index);
                }
                blockIndex = index;
                last.push_back(conflicts);
                clauses.push_back(std::move(block));
            } else {
                marks.push_back(trail.size());
                ok = assert_literal(id, {0, 0});
            }
        }
    }
};

int main(int argc, char **argv) try {
    if (argc != 3) {
        cerr << "usage: solve MODE(0..3) MILLISECONDS < puzzles.txt\n";
        return 1;
    }
    int mode = stoi(argv[1]), ms = stoi(argv[2]);
    if (mode < 0 || mode > 3 || ms < 0)
        return 1;
    string grid;
    while (cin >> grid) {
        auto start = Clock::now();
        Solver solver;
        solver.mode = mode;
        solver.deadline = start + chrono::milliseconds(ms);
        if (solver.init(grid))
            solver.search();
        double t = chrono::duration<double, milli>(Clock::now() - start).count();
        cout << t << " " << (solver.stopped ? "unknown" : to_string(solver.solutions.size())) << " "
             << solver.nodes << " " << solver.conflicts << " " << solver.total;
        for (const auto &m : solver.solutions)
            cout << " " << m;
        cout << endl;
    }
} catch (const exception &e) {
    cerr << e.what() << '\n';
    return 1;
}
