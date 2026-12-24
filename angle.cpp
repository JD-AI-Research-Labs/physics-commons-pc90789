// PC-90789. Exact coefficient check for the six-permutation determinant.
// C++17 with GCC or Clang on a platform supporting signed __int128.
#include <array>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <utility>
#include <vector>

using namespace std;

void require(bool ok) {
    if (!ok) {
        fputs("Coefficient check failed.\n", stderr);
        exit(1);
    }
}

// Every polynomial operation is checked for integer overflow.
struct Z {
    __int128 v;
    Z(int x = 0) : v(x) {}
    friend Z operator+(Z x, Z y) {
        Z z;
        require(!__builtin_add_overflow(x.v, y.v, &z.v));
        return z;
    }
    friend Z operator-(Z x, Z y) {
        Z z;
        require(!__builtin_sub_overflow(x.v, y.v, &z.v));
        return z;
    }
    friend Z operator*(Z x, Z y) {
        Z z;
        require(!__builtin_mul_overflow(x.v, y.v, &z.v));
        return z;
    }
};

// Exponents of a,b,c,h,z,q. Set d=p=1 by homogeneity.
using Mon = array<int, 6>;
using Poly = map<Mon, Z>;

Poly variable(int i) {
    Mon m{};
    m.at(i) = 1;
    return {{m, 1}};
}
Poly operator+(Poly x, const Poly& y) {
    for (auto [i, t] : y) x[i] = x[i] + t;
    return x;
}
Poly operator-(Poly x, const Poly& y) {
    for (auto [i, t] : y) x[i] = x[i] - t;
    return x;
}
Poly operator*(const Poly& x, const Poly& y) {
    Poly out;
    for (auto [i, u] : x) for (auto [j, v] : y) {
        Mon m;
        for (int k = 0; k < 6; ++k) m[k] = i[k] + j[k];
        out[m] = out[m] + u * v;
    }
    return out;
}
Poly operator*(Z t, Poly x) {
    for (auto& entry : x) entry.second = entry.second * t;
    return x;
}
Poly square(const Poly& x) { return x * x; }

// Elements A + B sqrt(R).
const Poly one{{Mon{}, 1}}, q = variable(5), R = 3 * q * (4 * one + 3 * q);
struct Elem { Poly A, B; };
Elem operator+(Elem x, Elem y) { return {x.A + y.A, x.B + y.B}; }
Elem operator-(Elem x, Elem y) { return {x.A - y.A, x.B - y.B}; }
Elem operator*(Elem x, Elem y) {
    return {x.A * y.A + R * x.B * y.B, x.A * y.B + x.B * y.A};
}
Elem operator*(Poly x, Elem y) { return {x * y.A, x * y.B}; }
Elem square(Elem x) { return x * x; }

// Fix the color carrying the first weight and multiply the two determinants
// obtained by exchanging the other weights (quadratic conjugation).
Poly conjugate_product(int k) {
    auto a = variable(0), b = variable(1), c = variable(2);
    auto h = variable(3), z = variable(4);
    auto S = a + b + c + one;
    Poly X[]{a - b - c - one, a + b - c - one, a + b + c - one};
    auto T = (6 * one + 6 * h + z) * (one + q);
    Elem w[3];
    w[k] = {(6 * one + 2 * h) * (one + q) - 2 * q, {}};
    w[(k + 1) % 3] = {2 * h * (one + q) + q, one};
    w[(k + 2) % 3] = {2 * h * (one + q) + q, -1 * one};
    Poly triangle = square(S);
    Elem D{square(square(T)) * square(S), {}}, sum{};
    for (int i = 0; i < 3; ++i) {
        auto x = X[(i + 1) % 3], y = X[(i + 2) % 3];
        triangle = triangle + x * y;
        auto half = x + y;
        for (auto& entry : half) {
            require(entry.second.v % 2 == 0);
            entry.second.v /= 2;
        }
        auto V = half * square(w[i]);
        sum = sum + V;
        D = D - (square(T) * (square(S) + x * y)) * square(w[i]);
        D = D + (2 * one) * square(V);
    }
    D = D - square(sum) - (2 * T * triangle) * (w[0] * w[1] * w[2]);
    return square(D.A) - R * square(D.B);
}

// Group by powers of a,b,c. Pack h,z,q in base 25. Each of the three
// factors has degree at most eight in h,z together and at most eight in q.
// Thus multiplication adds indices with no carry.
using Key = array<int, 3>;
using Groups = map<Key, vector<pair<int, Z>>>;
constexpr int size3 = 25 * 25 * 25;
using Dense = map<Key, vector<Z>>;

Groups group(const Poly& f) {
    Groups out;
    for (auto [m, t] : f) if (t.v) {
        auto [a,b,c,h,z,i] = m;
        require(a+b+c <= 4 && h+z <= 8 && i <= 8);
        out[{a,b,c}].emplace_back(625*h + 25*z + i, t);
    }
    return out;
}
Dense product(const Groups& f, const Groups& g) {
    Dense out;
    for (const auto& [x, u] : f) for (const auto& [y, v] : g) {
        Key key{x[0]+y[0], x[1]+y[1], x[2]+y[2]};
        auto& row = out[key];
        if (row.empty()) row.resize(size3);
        for (auto [i, s] : u) for (auto [j, t] : v)
            row[i+j] = row[i+j] + s*t;
    }
    return out;
}
Groups sparse(const Dense& f) {
    Groups out;
    for (const auto& [key, row] : f)
        for (int i = 0; i < size3; ++i)
            if (row[i].v) out[key].emplace_back(i, row[i]);
    return out;
}

int main() {
    auto F = group(conjugate_product(0)), G = group(conjugate_product(1));
    auto H = group(conjugate_product(2));
    const auto P = product(sparse(product(F, G)), H);
    const vector<Z> zero(size3);
    auto get = [&](Key x) -> const vector<Z>& {
        auto it = P.find(x);
        return it == P.end() ? zero : it->second;
    };
    int positive = 0, zeros = 0;
    for (int a = 0; a <= 13; ++a)
    for (int b = 0; b <= 13-a; ++b)
    for (int c = 0; c <= 13-a-b; ++c) {
        // Coefficients of (b+c)P.
        const auto& left = get({a,b-1,c});
        const auto& right = get({a,b,c-1});
        for (int h = 0; h <= 24; ++h)
        for (int z = 0; z <= 24-h; ++z)
        for (int i = 0; i < 24; ++i) {
            // Differentiate in q minus differentiate in p.
            int k = 625*h + 25*z + i;
            Z D = (i+1)*(left[k+1]+right[k+1]) - (24-i)*(left[k]+right[k]);
            require(D.v >= 0);
            if (a == 0 && b == 5 && c == 8 && h == 0 && z == 0 && i == 0)
                require(D.v > 0);
            if (D.v > 0) ++positive;
            else ++zeros;
        }
    }
    printf("Positive %d, zero %d, negative 0. Strict term b^5 c^8 p^23 verified.\n",
           positive, zeros);
}
