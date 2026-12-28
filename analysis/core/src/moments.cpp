// [[Rcpp::depends(RcppArmadillo, roptim)]]
#include <RcppArmadillo.h>
#include <roptim.h>
#include <array>
#include <cmath>
#include <map>
#include "poilog.hpp"

namespace {
// Rdqags evaluates the midpoint, five Gauss pairs and five additional pairs in its 21-point rule.
constexpr double weights[] = {0.1494455540029169, 0.0325581623079647,
    0.07503967481091995, 0.10938715880229764, 0.13470921731147333,
    0.14773910490133849, 0.011694638867371874, 0.054755896574351996,
    0.093125454583697605, 0.12349197626206585, 0.14277593857706008};
struct Part { double center, first, second; };
struct Context {
    int count;
    double mean, variance, factorial;
    std::array<Part,199> intervals;
    int used;
};
void density(double* z, int n, void* payload) {
    auto& ctx = *static_cast<Context*>(payload);
    if (n != 21 || ctx.used >= 199) Rcpp::stop("Unexpected Rdqags node layout");
    const double center = z[0];
    const double half = (z[2]-z[1])/(2*0.9739065285171717);
    double first = 0, second = 0;
    for (int j=0; j<n; ++j) {
        const double shift = z[j]-ctx.mean;
        const double value = hs_pln::my_f(z[j],ctx.count,ctx.mean,ctx.variance,ctx.factorial);
        const double w = weights[(j+1)/2]*value;
        first += w*shift;
        second += w*shift*shift;
        z[j] = value;
    }
    ctx.intervals[ctx.used++] = {center, half*first, half*second};
}
struct Score { double logp, dmu, dsigma; };
Score integrate(int count, double mean, double sigma) {
    const double variance = sigma*sigma;
    double mode = hs_pln::maxf(count,mean,variance);
    double lo = hs_pln::lower(count,mode,mean,variance);
    double hi = hs_pln::upper(count,mode,mean,variance);
    double tol=1e-5, result, error, work[400];
    int evaluations,status,limit=100,len=400,last,iw[100];
    Context ctx;
    ctx.count=count; ctx.mean=mean; ctx.variance=variance;
    ctx.factorial=lgamma(count+1); ctx.used=0;
    Rdqags(density,&ctx,&lo,&hi,&tol,&tol,&result,&error,&evaluations,
           &status,&limit,&len,&last,iw,work);
    if (status != 0) Rcpp::stop("Baseline integration failed");
    double prob = result*(1/std::sqrt(2*M_PI*variance));
    if (prob==0) return {std::log(1e-15),0,0};
    double first=0, second=0;
    // Sum the final subintervals, excluding parent intervals replaced by bisection.
    for (int i=0; i<last; ++i) {
        const double center=(work[i]+work[limit+i])*0.5;
        int k=0;
        while (k<ctx.used && ctx.intervals[k].center!=center) ++k;
        if (k==ctx.used) Rcpp::stop("Could not match the integration interval");
        first+=ctx.intervals[k].first;
        second+=ctx.intervals[k].second;
    }
    // Differentiate the integration limits from the log density ratio using the Leibniz rule.
    double left_mu=0, left_sigma=0, right_mu=0, right_sigma=0;
    auto boundary = [&](double z, double& dmu, double& dsigma) {
        const double slope = std::exp(z) + (z-mean)/variance - (count-1);
        const double f = hs_pln::my_f(z,count,mean,variance,ctx.factorial);
        // At the search boundary, the integration limit moves with the mode (search radius 40).
        if (std::abs(z-mode)>39.99999 || std::abs(z-mode)<0.00001) {
            dmu = f/(1+variance*std::exp(mode));
            dsigma = dmu*2*(mode-mean)/sigma;
        } else {
            dmu = f*(z-mode)/(variance*slope);
            dsigma = dmu*(z+mode-2*mean)/sigma;
        }
    };
    boundary(lo,left_mu,left_sigma);
    boundary(hi,right_mu,right_sigma);
    return {std::log(prob), (first/variance+right_mu-left_mu)/result,
            (second/(result*variance)-1)/sigma + (right_sigma-left_sigma)/result};
}
class Objective : public roptim::Functor {
    std::vector<int> y;
    std::vector<double> offset;
    std::vector<size_t> first;
    std::vector<Score> score;
    double last_mu=NAN, last_sigma=NAN, nll=0, gmu=0, gsigma=0;
public:
    int evaluations=0;
    double integrals=0;
    Objective(const std::vector<int>& counts,const std::vector<double>& rates,double depth)
        : y(counts),offset(y.size()),first(y.size()),score(y.size()) {
        std::map<std::pair<int,double>,size_t> seen;
        for (size_t i=0;i<y.size();++i) {
            first[i]=seen.emplace(std::make_pair(y[i],rates[i]),i).first->second;
            offset[i]=std::log(depth*rates[i]);
        }
    }
    void update(const arma::vec& x) {
        if (x[0]==last_mu && x[1]==last_sigma) return;
        last_mu=x[0]; last_sigma=x[1]; ++evaluations;
        nll=gmu=gsigma=0;
        for (size_t i=0;i<y.size();++i) {
            if (first[i]==i) {
                score[i]=integrate(y[i],x[0]+offset[i],x[1]);
                ++integrals;
            }
            const Score& s=score[first[i]];
            nll-=s.logp; gmu-=s.dmu; gsigma-=s.dsigma;
        }
    }
    double operator()(const arma::vec& x) override { update(x); return nll; }
    void Gradient(const arma::vec& x,arma::vec& g) override {
        update(x); g.set_size(2); g[0]=gmu; g[1]=gsigma;
    }
};
}
// [[Rcpp::export]]
Rcpp::List fit_moments(std::vector<int> y,std::vector<double> ref,double depth) {
    Objective obj(y,ref,depth);
    roptim::Roptim<Objective> opt("L-BFGS-B");
    opt.control.trace=0; opt.set_hessian(false);
    opt.set_lower(arma::vec({-arma::datum::inf,0.01}));
    arma::vec x={0,1}; opt.minimize(obj,x);

    arma::rowvec fit=opt.par().t();
    return Rcpp::List::create(Rcpp::Named("converged")=(opt.convergence()==0),Rcpp::Named("fit")=fit,Rcpp::Named("evaluations")=obj.evaluations,
                              Rcpp::Named("integrals")=obj.integrals);
}
// [[Rcpp::export]]
Rcpp::NumericVector check_objective(std::vector<int> y,std::vector<double> ref,double depth,double mu,double sigma) {
    Objective obj(y,ref,depth);
    arma::vec x={mu,sigma}, g(2);
    double value=obj(x); obj.Gradient(x,g);
    double original=0;
    for(size_t i=0;i<y.size();++i) {
        double p=hs_pln::poilog(y[i],mu+std::log(depth*ref[i]),sigma*sigma);
        original-=std::log(p==0?1e-15:p);
    }
    return Rcpp::NumericVector::create(original,value,g[0],g[1]);
}
