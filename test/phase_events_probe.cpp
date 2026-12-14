#include "JoSIM/PhaseEvents.hpp"
#include <cstring>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
int main() {
    std::cout<<std::setprecision(17);
    char command;
    while(std::cin>>command) {
        try {
            if(command=='Q') {
                uint64_t bits;std::cin>>bits;double value;std::memcpy(&value,&bits,8);
                std::cout<<JoSIM::detail::csv_round(value)<<"\n";
            } else {
                size_t n;double window,momentum,speed,threshold;
                std::cin>>n>>window>>momentum>>speed>>threshold;
                std::vector<double> times(n),values(n);
                for(auto& x:times) { std::cin>>x; }
                for(auto& x:values) { std::cin>>x; }
                if(!std::cin) { return 2; }
                auto events=JoSIM::detail::phase_events(times,values,window,momentum,speed,threshold);
                for(const auto& group:events) {
                    std::cout<<group.size();for(auto x:group) { std::cout<<" "<<x; }std::cout<<" ";
                }
                std::cout<<"\n";
            }
        } catch(const std::exception& error) { std::cout<<"E "<<error.what()<<"\n"; }
    }
}
