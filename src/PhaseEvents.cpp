#include "JoSIM/PhaseEvents.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
using namespace JoSIM::detail;

double JoSIM::detail::csv_round(double value) {
    // Preserve JoSIM CSV's scientific setprecision(6), including time values.
    char text[64];
    std::snprintf(text,sizeof(text),"%.6e",value);
    const double rounded=std::strtod(text,nullptr);
    if(!std::isfinite(rounded)) { throw std::runtime_error("Nonfinite rounded output"); }
    return rounded;
}

std::array<std::vector<double>,2> JoSIM::detail::phase_events(const std::vector<double>& times,
    const std::vector<double>& phase,double window,double momentum,double speed,double threshold) {
    const size_t n=phase.size();
    if(n<2 || times.size()!=n) { throw std::runtime_error("Phase detection needs at least two samples"); }
    const double dt=(times.back()-times.front())/static_cast<double>(n-1);
    if(!std::isfinite(dt) || dt<=0 || !std::isfinite(window) || !std::isfinite(momentum)
       || !std::isfinite(speed) || !std::isfinite(threshold) || threshold<=0 || speed<0) {
        throw std::runtime_error("Invalid phase detector settings");
    }
    const double roundedWindow=std::max(1.0,std::floor(window/dt+.5));
    // A window wider than twice the trace has identical endpoint shrinkage.
    const size_t win=static_cast<size_t>(std::min(roundedWindow,2.0*n+2));
    std::vector<double> smooth(n);
    if(win==1) { smooth=phase; }
    else {
        const size_t left=win/2,right=(win-1)/2;
        const double reference=phase.front();
        double total=0,correction=0;
        size_t start=0,end=0;
        const auto add=[&](double value) {
            const double updated=total+value;
            if(std::abs(total)>=std::abs(value)) { correction+=(total-updated)+value; }
            else { correction+=(value-updated)+total; }
            total=updated;
        };
        for(size_t i=0;i<n;++i) {
            const size_t newStart=i>left?i-left:0,newEnd=std::min(n,i+right+1);
            while(end<newEnd) { add(phase[end]-reference);++end; }
            while(start<newStart) { add(reference-phase[start]);++start; }
            smooth[i]=reference+(total+correction)/static_cast<double>(end-start);
        }
    }
    const double alpha=std::max(0.0,std::min(1.0,momentum));
    std::vector<double> ema(n,0);
    for(size_t i=1;i<n;++i) {
        ema[i]=alpha*ema[i-1]+(1-alpha)*(smooth[i]-smooth[i-1])/dt;
    }
    std::array<std::vector<double>,2> result;
    for(size_t direction=0;direction<2;++direction) {
        const double sign=direction==0?1:-1;
        size_t i=0;
        while(i<n) {
            if(sign*ema[i]<=0) { ++i;continue; }
            const size_t start=i;
            while(i+1<n && sign*ema[i+1]>0) { ++i; }
            const size_t end=i;
            size_t first=start;
            while(first<=end && sign*ema[first]<=speed) { ++first; }
            if(first<=end) {
                const double delta=smooth[end]-smooth[first];
                if(std::abs(delta)>=threshold) {
                    const double count=std::max(1.0,std::floor(std::abs(delta)/threshold));
                    if(!std::isfinite(count) || count>=static_cast<double>(std::numeric_limits<size_t>::max())) {
                        throw std::runtime_error("Phase event count overflow");
                    }
                    for(size_t jump=1;jump<=static_cast<size_t>(count);++jump) {
                        const double target=smooth[first]+sign*static_cast<double>(2*jump-1)*threshold/2;
                        for(size_t j=first;j<end;++j) {
                            const double v1=smooth[j]-target,v2=smooth[j+1]-target;
                            if(v1*v2<=0 && v2!=v1) {
                                const double frac=std::abs(v1)/std::abs(v2-v1);
                                const size_t index=std::min(n-1,static_cast<size_t>(std::max(0.0,std::floor(j+frac+.5))));
                                result[direction].push_back(times[index]);break;
                            }
                        }
                    }
                }
            }
            ++i;
        }
        std::sort(result[direction].begin(),result[direction].end());
    }
    return result;
}
