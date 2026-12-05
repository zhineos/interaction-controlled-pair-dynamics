// Full relative-coordinate CF4 in the exact exchange-symmetric momentum basis.
// No spectral projection or altered step coefficients.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <thread>
#include <vector>

namespace {
using Lane = double __attribute__((vector_size(16)));
using Complex = std::complex<double>;
constexpr int norb = 4;
constexpr int nstate = 16;

struct Grid {
    std::vector<Lane> re, im;
    explicit Grid(int lanes) : re(nstate * lanes), im(nstate * lanes) {}
};

struct Fiber {
    int m, n, lanes, edges, steps, stride, terms;
    const int *sites;
    const double *rates, *physical, *off, *coef;
    std::vector<Lane> weight, edge_lr, edge_li, edge_rr, edge_ri;
    Grid left, right, state, a, b, tmp, sum;
    double strength, scale, gauss1, gauss2, a_cf, b_cf, current_factor;
    static constexpr double pi = 3.1415926535897932384626433832795;

    Fiber(int n_, int m_, int ne_, int steps_, int terms_, const int *sites_, const int *multiplicity,
          const double *plus, const double *minus, const double *rate_, const double *physical_,
          const double *off_, const double *coeff_, double u_, double rad, double factor)
        : m(m_), n(n_), lanes(m / 2), edges(ne_), steps(steps_), stride(steps / 256), terms(terms_),
          sites(sites_), rates(rate_), physical(physical_), off(off_), coef(coeff_), weight(lanes),
          edge_lr(edges * lanes), edge_li(edges * lanes), edge_rr(edges * lanes), edge_ri(edges * lanes),
          left(lanes), right(lanes), state(lanes), a(lanes), b(lanes), tmp(lanes), sum(lanes),
          strength(u_ / (2 * n * n * rad)), scale(1 / rad),
          gauss1(.5 - std::sqrt(3.) / 6), gauss2(.5 + std::sqrt(3.) / 6),
          a_cf((3 - 2 * std::sqrt(3.)) / 12), b_cf((3 + 2 * std::sqrt(3.)) / 12), current_factor(factor) {
        for (int q = 0; q < lanes; ++q)
            weight[q] = Lane{double(multiplicity[2*q]), double(multiplicity[2*q+1])};
        for (int e = 0; e < edges; ++e) {
            for (int q = 0; q < lanes; ++q) {
                const int p = 2*(e*m+2*q);
                const int j = e*lanes+q;
                edge_lr[j] = Lane{plus[p], plus[p+2]};
                edge_li[j] = Lane{plus[p+1], plus[p+3]};
                edge_rr[j] = Lane{minus[p], minus[p+2]};
                edge_ri[j] = Lane{minus[p+1], minus[p+3]};
            }
        }
    }

    void load(const double *input) {
        for (int p = 0; p < nstate; ++p) {
            for (int q = 0; q < lanes; ++q) {
                const int lo = 2*(2*q*nstate+p);
                const int hi = lo+2*nstate;
                state.re[p*lanes+q] = Lane{input[lo], input[hi]};
                state.im[p*lanes+q] = Lane{input[lo+1], input[hi+1]};
            }
        }
    }

    void store(double *output) const {
        for (int p = 0; p < nstate; ++p) {
            for (int q = 0; q < lanes; ++q) {
                const int lo = 2*(2*q*nstate+p);
                const int hi = lo+2*nstate;
                const auto xr = state.re[p*lanes+q], xi = state.im[p*lanes+q];
                output[lo] = xr[0]; output[hi] = xr[1];
                output[lo+1] = xi[0]; output[hi+1] = xi[1];
            }
        }
    }

    void fill(double s1, double s2, double c1, double c2, bool current) {
        for (auto *M : {&left, &right}) {
            std::fill(M->re.begin(), M->re.end(), Lane{});
            std::fill(M->im.begin(), M->im.end(), Lane{});
        }
        for (int e = 0; e < edges; ++e) {
            Complex amp = c1*std::polar(1., -pi*s1*rates[e]);
            if (current)
                amp *= Complex(0., physical[e]);
            else
                amp = (amp+c2*std::polar(1., -pi*s2*rates[e]))*scale;
            const int dst = sites[e]*lanes;
            for (int q = 0; q < lanes; ++q) {
                const int j = e*lanes+q, i = dst+q;
                const auto a0 = edge_lr[j], a1 = edge_li[j], b0 = edge_rr[j], b1 = edge_ri[j];
                left.re[i] += a0*amp.real()-a1*amp.imag();
                left.im[i] += a0*amp.imag()+a1*amp.real();
                right.re[i] += b0*amp.real()-b1*amp.imag();
                right.im[i] += b0*amp.imag()+b1*amp.real();
            }
        }
    }

    template<bool current>
    double apply(const Grid &x, const Grid &prev, Grid &y, double scale_t, double scale_prev,
                 double cr, double ci) {
        double result = 0.;
        for (int i = 0; i < norb; ++i) {
            for (int j = 0; j < norb; ++j) {
                const int p = i*norb+j, offp = p*lanes;
                double dr = 0., di = 0.;
                if (!current && i == j) {
                    Lane vr{}, vi{};
                    for (int q = 0; q < lanes; ++q) {
                        vr += weight[q]*x.re[offp+q];
                        vi += weight[q]*x.im[offp+q];
                    }
                    dr = strength*(vr[0]+vr[1]);
                    di = strength*(vi[0]+vi[1]);
                }
                const double shift = current ? 0. : off[p]*scale;
                Lane accum{};
                for (int q = 0; q < lanes; ++q) {
                    const int pq = offp+q;
                    const auto xr = x.re[pq], xi = x.im[pq];
                    Lane yr = xr*shift+dr, yi = xi*shift+di;
                    #pragma clang loop unroll(full)
                    for (int l = 0; l < norb; ++l) {
                        const int q1 = (i*norb+l)*lanes+q, q2 = (j*norb+l)*lanes+q;
                        const int q3 = (l*norb+j)*lanes+q;
                        const auto lr = left.re[q1], li = left.im[q1], rr = right.re[q2], ri = right.im[q2];
                        const auto zr = x.re[q3], zi = x.im[q3], wr = x.re[q1], wi = x.im[q1];
                        yr += lr*zr-li*zi+wr*rr-wi*ri;
                        yi += lr*zi+li*zr+wr*ri+wi*rr;
                    }
                    if constexpr (current) {
                        accum += weight[q]*(xr*yr+xi*yi);
                    } else {
                        yr = scale_t*yr+scale_prev*prev.re[pq];
                        yi = scale_t*yi+scale_prev*prev.im[pq];
                        y.re[pq] = yr; y.im[pq] = yi;
                        sum.re[pq] += cr*yr-ci*yi;
                        sum.im[pq] += ci*yr+cr*yi;
                    }
                }
                result += accum[0]+accum[1];
            }
        }
        return result;
    }

    void exponential() {
        for (int i = 0; i < nstate*lanes; ++i) {
            sum.re[i] = coef[0]*state.re[i];
            sum.im[i] = coef[0]*state.im[i];
        }
        a = state;
        apply<false>(a, a, b, 1, 0, coef[2], coef[3]);
        for (int t = 2; t < terms; ++t) {
            apply<false>(b, a, tmp, 2, -1, coef[2*t], coef[2*t+1]);
            std::swap(a, b); std::swap(b, tmp);
        }
        std::swap(state, sum);
    }

    void run(const double *initial, double *frames, double *current) {
        load(initial);
        const double ds = .125/steps;
        for (int j = 0; j <= steps; ++j) {
            const double s = j*ds;
            if (j % stride == 0)
                store(frames+2*size_t(j/stride)*m*nstate);
            fill(s, s, 1, 0, true);
            current[j] = current_factor*apply<true>(state, state, tmp, 0, 0, 0, 0);
            if (j < steps) {
                const double s1 = (j+gauss1)*ds, s2 = (j+gauss2)*ds;
                fill(s1, s2, b_cf, a_cf, false); exponential();
                fill(s1, s2, a_cf, b_cf, false); exponential();
            }
        }
    }
};
}

extern "C" int molecular_cf4(int fibers, int n, int m, int edges, int steps, int terms,
                             const int *sites, const int *weights, const double *plus, const double *minus,
                             const double *rates, const double *physical, const double *off, const double *coef,
                             const double *initial, double u, double radius, double factor,
                             double *frames, double *current) {
    if (fibers < 1 || m % 2 || steps % 256 || terms < 2 || radius <= 0)
        return 1;
    std::atomic<int> status(0);
    std::vector<std::thread> threads;
    try {
        for (int f = 0; f < fibers; ++f) {
            threads.emplace_back([=, &status]() {
                try {
                    Fiber job(n, m, edges, steps, terms, sites, weights,
                              plus+2*size_t(f)*edges*m, minus+2*size_t(f)*edges*m,
                              rates, physical, off, coef, u, radius, factor);
                    job.run(initial+2*size_t(f)*m*nstate, frames+2*size_t(f)*257*m*nstate,
                            current+size_t(f)*(steps+1));
                } catch (...) {
                    status.store(2);
                }
            });
        }
    } catch (...) {
        status.store(2);
    }
    for (auto &t : threads) t.join();
    return status.load();
}
