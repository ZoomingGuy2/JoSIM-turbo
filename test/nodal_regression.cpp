// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include <JoSIM/NodalReduction.hpp>
#include <JoSIM/SymmetricSolve.hpp>
#include <JoSIM/VectorMath.hpp>
#include <suitesparse/klu.h>
#include "../src/StableFactor.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <stdexcept>
#include <vector>
using namespace JoSIM::detail;
struct Matrix {
    std::vector<int64_t> rp{0},ci;std::vector<double> nz;
    explicit Matrix(const std::vector<std::map<size_t,double>>& rows) {
        for(const auto& row:rows) { for(const auto& t:row) {ci.push_back(t.first);nz.push_back(t.second);}rp.push_back(nz.size()); }
    }
};
void require(bool test,const char* message) {if(!test) {throw std::runtime_error(message);}}
std::vector<double> reference(Matrix a,std::vector<double> b) {
    klu_l_common c;klu_l_defaults(&c);
    auto* s=klu_l_analyze(a.rp.size()-1,a.rp.data(),a.ci.data(),&c);
    auto* n=s?klu_l_factor(a.rp.data(),a.ci.data(),a.nz.data(),s,&c):nullptr;
    const bool ok=n && klu_l_tsolve(s,n,b.size(),1,b.data(),&c);
    klu_l_free_numeric(&n,&c);klu_l_free_symbolic(&s,&c);require(ok,"Reference solve failed");return b;
}
void close(double actual,double expected) {
    require(std::isfinite(actual) && std::abs(actual-expected)<1e-11+1e-10*std::abs(expected),"Numerical mismatch");
}
void residual(const Matrix& a,const std::vector<double>& b,const std::vector<double>& x) {
    for(size_t i=0;i<b.size();++i) {
        double error=-b[i],scale=std::abs(b[i]);
        for(auto k=a.rp[i];k<a.rp[i+1];++k) {const double v=a.nz[k]*x[a.ci[k]];error+=v;scale+=std::abs(v);}
        require(std::isfinite(error) && std::abs(error)<1e-11*scale+1e-14,"Original matrix row was not preserved");
    }
}
void algebra() {
    for(double sign:{-1.0,1.0}) {
        for(bool prescribed:{false,true}) {
            std::vector<std::map<size_t,double>> rows(prescribed?7:6);
            rows[0]={{2,1},{3,1}};if(prescribed) {rows[0][6]=sign;}
            rows[1]={{2,-1},{3,-1},{5,1}};
            rows[2]={{0,1},{1,-1},{2,-3}};
            rows[3]={{3,-.7},{4,1}};
            rows[4]={{0,1},{1,-1},{4,-.2}};
            rows[5]={{1,1},{5,-4}};
            if(prescribed) {rows[6]={{0,sign}};}
            Matrix a(rows);std::vector<uint8_t> kinds{0,0,1,2,3,4};if(prescribed) {kinds.push_back(5);}
            NodalReduction plan;require(plan.build(a.rp,a.ci,a.nz,kinds),"Schur plan rejected valid circuit");
            require(plan.size()==(prescribed?1u:2u),"Wrong reduced size");
            SymmetricSolve symmetric;require(symmetric.factor(plan.rp,plan.ci,plan.nz),"Nodal SPD matrix rejected");
            symmetric.pack_projection(plan);
            for(size_t iteration=0;iteration<20;++iteration) {
                std::vector<double> b(rows.size());for(size_t i=0;i<b.size();++i) {b[i]=std::sin((i+1)*(iteration+1));}
                const auto expected=reference(a,b);auto actual=b;
                plan.project(actual);symmetric.solve(plan.rhs);plan.expand(actual);
                for(size_t i=0;i<b.size();++i) {close(actual[i],expected[i]);}residual(a,b,actual);
                const auto& layout=symmetric.solve_projected(plan,b);
                std::vector<double> fused(b.size());
                plan.expand_into(b,fused,true,&layout);
                require(fused==actual,"Fused scalar projection changed the solution");
            }
            // Only requested/consumed variables are reconstructed, including
            // transitive voltage dependencies. All-trace mode reconstructs all.
            std::vector<bool> needed(rows.size());needed[0]=needed[4]=true;
            require(plan.build(a.rp,a.ci,a.nz,kinds,needed),"Selective plan rejected");
            std::vector<double> b(rows.size(),.3);const auto expected=reference(a,b);auto actual=b;
            plan.project(actual);symmetric.solve(plan.rhs);plan.expand(actual,false);
            close(actual[0],expected[0]);close(actual[4],expected[4]);
        }
    }
    // Fully prescribed systems are handled analytically, including source reaction current.
    Matrix known({{{1,1},{2,1}},{{0,1},{1,-2}},{{0,1}}});
    NodalReduction plan;require(plan.build(known.rp,known.ci,known.nz,{0,1,5}),"Prescribed system rejected");
    require(plan.size()==0,"Expected zero-dimensional solve");std::vector<double> b{.2,.4,.6},actual=b;
    plan.project(actual);plan.expand(actual);residual(known,b,actual);
    // Extreme hidden currents must still overflow visibly when unobserved.
    Matrix extreme({{{1,1}},{{0,1},{1,-1e-13}}});
    require(plan.build(extreme.rp,extreme.ci,extreme.nz,{0,1},{true,false}),"Extreme plan rejected unexpectedly");
    std::vector<double> hidden{0,0};plan.project(hidden);plan.rhs[0]=1e300;plan.expand(hidden,false);
    require(!std::isfinite(hidden[1]),"Selective reconstruction hid an overflowing current");
    Matrix coupled({{{2,1}},{{3,1}},{{0,1},{2,-3},{3,.2}},{{1,1},{2,.2},{3,-4}}});
    require(plan.build(coupled.rp,coupled.ci,coupled.nz,{0,0,4,4}),"Coupled inductor reduction rejected");
    require(plan.size()==2,"Coupled inductor currents were retained");
    SymmetricSolve coupledFactor;
    require(coupledFactor.factor(plan.rp,plan.ci,plan.nz),"Coupled pivots did not preserve symmetry");
    const std::vector<double> coupledRhs{.6,.4,.8,.1};
    actual=coupledRhs;plan.project(actual);coupledFactor.solve(plan.rhs);plan.expand(actual);
    residual(coupled,coupledRhs,actual);
    Matrix groundedShort({{{1,1}},{{0,1}}});
    require(plan.build(groundedShort.rp,groundedShort.ci,groundedShort.nz,{0,1}),"Grounded short rejected");
    const std::vector<double> shortRhs{.6,.4};
    actual=shortRhs;plan.project(actual);plan.expand(actual);residual(groundedShort,shortRhs,actual);
    Matrix floatingShort({{{0,2},{2,1}},{{1,2},{2,-1}},{{0,1},{1,-1}}});
    require(!plan.build(floatingShort.rp,floatingShort.ci,floatingShort.nz,{0,0,1}),"Floating short accepted");
    NodalReduction blocked;
    require(!blocked.build(coupled.rp,coupled.ci,coupled.nz,{0,0,4,4},
        std::vector<bool>{},std::vector<bool>{},false,std::vector<size_t>{},false),
        "Coupled reduction opt-in was bypassed");
    // Unobserved nodes may be eliminated outright. Live low-degree nodes
    // removed from the solve still have to be reconstructed at each step.
    Matrix path({{{0,4},{1,-2}},{{0,-2},{1,5},{2,-1}},{{1,-1},{2,2},{3,-.25}},{{2,-.25},{3,1.5}}});
    require(plan.build(path.rp,path.ci,path.nz,{0,0,0,0},{true,false,true,true},{},true),
            "Algebraic node reduction rejected a valid path");
    require(plan.algebraicNodes()>1 && plan.size()<3,"Low-degree live phases were not eliminated");
    const std::vector<double> rhs{0.3,-0.1,0.7,0.2};
    const auto expected=reference(path,rhs);
    SymmetricSolve factor;
    require(factor.factor(plan.rp,plan.ci,plan.nz),"Algebraic pivots did not preserve symmetry");
    factor.pack_projection(plan);
    auto recovered=rhs;
    const auto& layout=factor.solve_projected(plan,rhs);
    plan.expand_into(rhs,recovered,false,&layout);
    for (size_t node:{0u,2u,3u}) { close(recovered[node],expected[node]); }
    plan.expand_into(rhs,recovered,true,&layout);
    residual(path,rhs,recovered);
}
void symmetric() {
    std::mt19937_64 random(234);
    for(size_t n:{1u,7u,31u,100u}) {
        std::vector<std::map<size_t,double>> rows(n);
        for(size_t i=0;i<n;++i) {rows[i][i]=.1+(i%5)*.03;}
        for(size_t i=0;i<n;++i) {for(size_t j=i+1;j<n;++j) {
            if(random()%13==0 || j==i+1) {const double weight=.01+(random()%100)*.001;rows[i][i]+=weight;rows[j][j]+=weight;rows[i][j]=-weight;rows[j][i]=-weight;}
        }}
        Matrix a(rows);SymmetricSolve factor;require(factor.factor(a.rp,a.ci,a.nz),"SPD factorization failed");
        for(size_t round=0;round<5;++round) {
            std::vector<double> b(n);for(auto& v:b) {v=static_cast<int>(random()%100)-50;}
            auto x=b;factor.solve(x);residual(a,b,x);const auto expected=reference(a,b);for(size_t i=0;i<n;++i) {close(x[i],expected[i]);}
        }
    }
    // Long repeated cells exercise the separator-based ordering and symbolic
    // cache with nonuniform values, independent of the original numbering.
    constexpr size_t chainSize=1024;
    const auto index=[&](size_t i) {return (i*17)%chainSize;};
    for(double scale:{1.0,2.0}) {
        std::vector<std::map<size_t,double>> rows(chainSize);
        for(size_t i=0;i<chainSize;++i) {rows[i][i]=0.25;}
        const auto link=[&](size_t a,size_t b,double weight) {
            const auto u=index(a),v=index(b);
            rows[u][u]+=weight;rows[v][v]+=weight;
            rows[u][v]=-weight;rows[v][u]=-weight;
        };
        for(size_t i=0;i+2<chainSize;i+=2) {
            link(i,i+1,scale*0.4);
            link(i+1,i+2,0.13);
            link(i,i+2,0.2);
        }
        link(chainSize-2,chainSize-1,scale*0.4);
        Matrix a(rows);SymmetricSolve factor;
        require(factor.factor(a.rp,a.ci,a.nz),"Repeated-cell SPD matrix rejected");
        std::vector<double> b(chainSize);
        for(size_t i=0;i<b.size();++i) {b[i]=std::cos(i*0.02);}
        auto x=b;factor.solve(x);residual(a,b,x);
        const auto expected=reference(a,b);
        for(size_t i=0;i<x.size();++i) {close(x[i],expected[i]);}
    }
    SymmetricSolve s;
    Matrix indefinite({{{0,1},{1,2}},{{0,2},{1,1}}});require(!s.factor(indefinite.rp,indefinite.ci,indefinite.nz),"Indefinite matrix accepted");
    Matrix asymmetric({{{0,2},{1,1}},{{1,2}}});require(!s.factor(asymmetric.rp,asymmetric.ci,asymmetric.nz),"Asymmetric matrix accepted");
    Matrix singular({{{0,1},{1,-1}},{{0,-1},{1,1}}});require(!s.factor(singular.rp,singular.ci,singular.nz),"Singular matrix accepted");
}
// A well-conditioned chain on which KLU's default pivot threshold loses every
// digit: each pivot is small, but not small enough to be exchanged.
void pivot_growth() {
    for(size_t n:{20u,40u,200u}) {
        std::vector<std::map<size_t,double>> rows(n);
        for(size_t i=0;i+1<n;++i) {rows[i][i]=0.002;rows[i+1][i]=1;rows[i][n-1]=1;}
        Matrix a(rows);std::vector<double> expected(n),b(n,0);
        for(size_t i=0;i<n;++i) {expected[i]=std::sin(i+1.0);}
        for(size_t i=0;i<n;++i) {for(auto k=a.rp[i];k<a.rp[i+1];++k) {b[i]+=a.nz[k]*expected[a.ci[k]];}}
        klu_l_common c;klu_l_defaults(&c);
        auto* s=klu_l_analyze(n,a.rp.data(),a.ci.data(),&c);
        auto* plain=s?klu_l_factor(a.rp.data(),a.ci.data(),a.nz.data(),s,&c):nullptr;
        const bool grows=plain && klu_l_rgrowth(a.rp.data(),a.ci.data(),a.nz.data(),s,plain,&c) && !(c.rgrowth>1e-20);
        klu_l_free_numeric(&plain,&c);
        auto* stable=s?factor_stable(a.rp,a.ci,a.nz,s,c):nullptr;auto x=b;
        const bool solved=stable && klu_l_tsolve(s,stable,n,1,x.data(),&c);
        klu_l_free_numeric(&stable,&c);klu_l_free_symbolic(&s,&c);
        require(grows,"Chain no longer grows with the default threshold");require(solved,"Chain was not solved");
        for(size_t i=0;i<n;++i) {close(x[i],expected[i]);}
    }
}
void vector_math() {
    std::vector<double> angles{-0.0,0.0,1e-300,-1e-300,1e16,-1e16,
        std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()};
    for(int i=-2048;i<=2048;++i) {
        const double angle=i*3.14159265358979323846/2;
        angles.push_back(angle);angles.push_back(std::nextafter(angle,INFINITY));angles.push_back(std::nextafter(angle,-INFINITY));
    }
    std::mt19937_64 random(932);for(int i=0;i<16000;++i) {angles.push_back((double(random())/double(random.max())-.5)*1.999e6);}
    std::vector<double> values(angles.size());sine_batch(angles.data(),values.data(),angles.size(),true);
    double maximum=0;
    for(size_t i=0;i<angles.size();++i) {
        const double expected=std::sin(angles[i]);
        if(std::isnan(expected)) {require(std::isnan(values[i]),"Non-finite sine changed");continue;}
        const double ulp=std::abs(std::nextafter(expected,INFINITY)-expected);
        const double error=std::abs(values[i]-expected);maximum=std::max(maximum,error/ulp);
        require(error<=8*ulp,"Vector sine error exceeds eight scalar-result ULPs");
        if(expected==0) {require(std::signbit(expected)==std::signbit(values[i]),"Signed sine zero changed");}
    }
    std::cout<<"Vector sine available="<<vector_sine_available()<<" max observed scalar-result ULP error="<<maximum<<'\n';
}
int main() {
    try {algebra();symmetric();pivot_growth();vector_math();}
    catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
