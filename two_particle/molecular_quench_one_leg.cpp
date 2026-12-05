// One-electron scalar-gauge CF4 on independent momentum blocks.
// Factors X obey i dX/dt = h X, so X X^dagger is the evolved density.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <thread>
#include <vector>

namespace {
using Vec = double __attribute__((vector_size(16)));
constexpr int width = 4;
constexpr int size = width * width;
constexpr int frames = 257;

struct Mat {
    Vec re[size], im[size];
};

Mat load_pair(const double *p) {
    Mat z;
    for (int j = 0; j < size; ++j) {
        z.re[j] = Vec{p[2*j],p[2*(size+j)]};
        z.im[j] = Vec{p[2*j+1],p[2*(size+j)+1]};
    }
    return z;
}

void store_pair(const Mat &z, double *p) {
    for (int j = 0; j < size; ++j) {
        p[2*j]=z.re[j][0];         p[2*j+1]=z.im[j][0];
        p[2*(size+j)]=z.re[j][1];  p[2*(size+j)+1]=z.im[j][1];
    }
}

Mat combine(const std::vector<Mat> &blocks, const double *phases) {
    Mat a{};
    for (std::size_t k = 0; k < blocks.size(); ++k) {
        const auto &b = blocks[k];
        const double u=phases[2*k], v=phases[2*k+1];
        for (int j = 0; j < size; ++j) {
            a.re[j] += b.re[j]*u-b.im[j]*v;
            a.im[j] += b.re[j]*v+b.im[j]*u;
        }
    }
    return a;
}

Mat multiply(const Mat &h, const Mat &x) {
    Mat y{};
    for (int i = 0; i < width; ++i) {
        #pragma clang loop unroll(full)
        for (int k = 0; k < width; ++k) {
            const Vec r=h.re[width*i+k], s=h.im[width*i+k];
            #pragma clang loop unroll(full)
            for (int j = 0; j < width; ++j) {
                const int a=width*i+j, b=width*k+j;
                y.re[a] += r*x.re[b]-s*x.im[b];
                y.im[a] += r*x.im[b]+s*x.re[b];
            }
        }
    }
    return y;
}

Vec inner_real(const Mat &x, const Mat &y) {
    Vec ans{};
    for (int j = 0; j < size; ++j)
        ans += x.re[j]*y.re[j]+x.im[j]*y.im[j];
    return ans;
}

Mat exponential(const Mat &h, const Mat &x, const double *coeff, int terms) {
    Mat a=x, b=multiply(h,x), ans;
    for (int j = 0; j < size; ++j) {
        ans.re[j]=coeff[0]*a.re[j]+coeff[2]*b.re[j]-coeff[3]*b.im[j];
        ans.im[j]=coeff[0]*a.im[j]+coeff[2]*b.im[j]+coeff[3]*b.re[j];
    }
    for (int k = 2; k < terms; ++k) {
        Mat next=multiply(h,b);
        for (int j = 0; j < size; ++j) {
            next.re[j]=2*next.re[j]-a.re[j];
            next.im[j]=2*next.im[j]-a.im[j];
            ans.re[j] += coeff[2*k]*next.re[j]-coeff[2*k+1]*next.im[j];
            ans.im[j] += coeff[2*k]*next.im[j]+coeff[2*k+1]*next.re[j];
        }
        a=b;
        b=next;
    }
    return ans;
}

void chunk(int begin, int end, int count, int rates, int steps, int terms,
           const double *kinetic, const double *velocity,
           const double *phase, const double *first, const double *second,
           const double *offset, const double *coef,
           const double *initial, const double *weights, double *samples, double *output) {
    std::vector<Mat> h(rates), jop(rates);
    const int stride=steps/(frames-1);
    for (int momentum = begin; momentum < end; momentum += 2) {
        const std::size_t pos=2*std::size_t(momentum)*size;
        for (int k = 0; k < rates; ++k) {
            const std::size_t p=2*std::size_t(k)*count*size+pos;
            h[k]=load_pair(kinetic+p);
            jop[k]=load_pair(velocity+p);
        }
        Mat x=load_pair(initial+pos);
        const Vec w{weights[momentum],weights[momentum+1]};
        for (int i = 0; i <= steps; ++i) {
            const std::size_t p=2*std::size_t(i)*rates;
            const Vec current=w*inner_real(x,multiply(combine(jop,phase+p),x));
            output[i]+=current[0]+current[1];
            if (i % stride == 0)
                store_pair(x,samples+2*std::size_t(i/stride)*count*size+pos);
            if (i < steps) {
                for (const double *c : {first,second}) {
                    Mat a=combine(h,c+p);
                    for (int j = 0; j < width; ++j)
                        a.re[(width+1)*j] += offset[j];
                    x=exponential(a,x,coef,terms);
                }
            }
        }
    }
}
}

extern "C" int quench_one_leg(int count, int rates, int steps, int terms, int workers,
                               const double *kinetic, const double *velocity, const double *phase,
                               const double *first, const double *second, const double *offset,
                               const double *coef, const double *initial, const double *weights,
                               double *samples, double *current) {
    if (count < 2 || count % 2 || rates < 1 || steps < 256 || steps % 256 || terms < 2 || workers < 1)
        return 1;
    workers=std::min(workers,count/2);
    std::vector<double> partial(std::size_t(workers)*(steps+1));
    std::vector<std::thread> threads;
    bool failed=false;
    try {
        for (int j = 0; j < workers; ++j) {
            const int begin=2*(count/2*j/workers), end=2*(count/2*(j+1)/workers);
            threads.emplace_back(chunk,begin,end,count,rates,steps,terms,
                                 kinetic,velocity,phase,first,second,offset,coef,initial,weights,
                                 samples,partial.data()+std::size_t(j)*(steps+1));
        }
    } catch (...) {
        failed=true;
    }
    for (auto &t : threads) t.join();
    if (failed) return 2;
    for (int i = 0; i <= steps; ++i) {
        current[i]=0;
        for (int j = 0; j < workers; ++j)
            current[i]+=partial[std::size_t(j)*(steps+1)+i];
    }
    return 0;
}
