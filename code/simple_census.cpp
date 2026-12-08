// Exhaustive graph6 certificate with integer bordered Laplacian adjugates.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using Integer = int64_t;
constexpr int limit = 10;
constexpr Integer scale = Integer(1) << 22;
constexpr Integer harmonic_denominator = 2520; // divisible by 1 through 10
using Row = std::array<Integer,limit>;
using Matrix = std::array<Row,limit>;

struct Network {
    int n = 0, volume = 0, edges = 0;
    std::array<int,limit> degree{}, labels{};
    std::array<std::array<bool,limit>,limit> adjacent{};
    Row ticks{};
    std::array<Matrix,limit> adjugate{};
    std::array<Row,limit> hit{};

    explicit Network(const std::string& graph6) {
        n = graph6.at(0) - 63;
        assert(n >= 2 && n <= limit);
        int bit = 0;
        for (int j=1; j<n; ++j) for (int i=0; i<j; ++i, ++bit) {
            int val = graph6.at(1+bit/6)-63;
            if ((val >> (5-bit%6)) & 1) {
                adjacent[i][j]=adjacent[j][i]=true;
                ++degree[i]; ++degree[j]; ++edges;
            }
        }
        volume=2*edges;
    }

    // The inverse grounded at the last vertex gives all directed hitting times.
    // A successful inexpensive bound certifies a graph away from the leaders.
    bool screen(Integer base_num, long double& start_margin) const {
        Matrix numerator{}, enlarged{};
        Row hit{};
        Integer det=1;
        for (int v=0;v<n-1;++v) {
            Row col{};
            Integer next=degree[v]*det, vhit=degree[v]*det;
            for (int j=0;j<v;++j) if (adjacent[v][j]) {
                vhit+=hit[j];
                for (int i=0;i<v;++i) col[i]+=numerator[i][j];
            }
            for (int i=0;i<v;++i) if (adjacent[v][i]) next-=col[i];
            for (int i=0;i<v;++i) {
                hit[i]=(next*hit[i]+col[i]*vhit)/det;
                enlarged[i][v]=enlarged[v][i]=col[i];
                for (int j=0;j<=i;++j)
                    enlarged[i][j]=enlarged[j][i]=(next*numerator[i][j]+col[i]*col[j])/det;
            }
            enlarged[v][v]=det;
            hit[v]=vhit;
            numerator=enlarged;
            det=next;
        }
        Integer sum=0, strongest=0, first_loss=0;
        for (int j=0;j<n;++j) {
            Integer target=std::numeric_limits<Integer>::max();
            for (int i=0;i<n;++i) if (i!=j) {
                const Integer h=hit[i]-hit[j]+volume*(numerator[j][j]-numerator[i][j]);
                target=std::min(target,h);
            }
            sum+=target;
            strongest=std::max(strongest,target);
            first_loss=std::max(first_loss,degree[j]*target);
        }
        const Integer scaled_harmonic=base_num/(n-1)+harmonic_denominator/n;
        // H_n times mean(target) minus max(pi_j target_j).
        using Wide=__int128_t;
        Wide effective=Wide(scaled_harmonic)*sum*volume-Wide(first_loss)*n*harmonic_denominator;
        Wide denominator=Wide(det)*n*volume;
        if (effective<denominator*(base_num+2*harmonic_denominator)) return false;
        // For start x, all other targets belong to the priority sum at full cost.
        Integer start_numerator=2*(sum-strongest)-det*(n-1)*(n-1);
        if (start_numerator<=0) return false;
        start_margin=(long double)start_numerator/(2*det*(n-1))*(base_num/(n-1))/(long double)harmonic_denominator;
        return true;
    }

    // Extend an increasing ordered list of surviving sites by one new vertex.
    // D is the principal determinant on the current list, with empty D = 1.
    void enumerate(int count, int next, Integer determinant) {
        if (count == n-1) return;
        const auto& old=adjugate[count];
        const auto& old_hit=hit[count];
        auto& enlarged=adjugate[count+1];
        auto& new_hit=hit[count+1];
        for (int v=next; v<n; ++v) {
            Row column{};
            Integer schur_numerator=degree[v]*determinant;
            Integer new_vertex_hit=degree[v]*determinant;
            for (int j=0; j<count; ++j) if (adjacent[labels[j]][v]) {
                new_vertex_hit+=old_hit[j];
                for (int i=0; i<count; ++i) column[i]+=old[i][j];
            }
            for (int j=0; j<count; ++j) if (adjacent[labels[j]][v]) schur_numerator-=column[j];
            assert(schur_numerator>0);
            const Integer signed_unit=((n-count-1)%2 ? -1 : 1);
            labels[count]=v;
            new_hit[count]=new_vertex_hit;
            // The target has n-count-1 sites, so its hitting time has sign (-1)^(n-count).
            const Integer sign=-signed_unit;
            ticks[v]+=sign*(new_vertex_hit*scale/schur_numerator);
            bool extend=count+1<n-1 && v+1<n;
            for (int i=0; i<count; ++i) {
                Integer numerator=schur_numerator*old_hit[i]+column[i]*new_vertex_hit;
                new_hit[i]=numerator/determinant;
                ticks[labels[i]]+=sign*(new_hit[i]*scale/schur_numerator);
                if (extend) {
                    enlarged[count][i]=enlarged[i][count]=column[i];
                    for (int j=0; j<=i; ++j) {
                        enlarged[i][j]=enlarged[j][i]=(schur_numerator*old[i][j]+column[i]*column[j])/determinant;
                    }
                }
            }
            if (extend) {
                enlarged[count][count]=determinant;
                enumerate(count+1,v+1,schur_numerator);
            }
        }
    }
};

struct Bound { long double lower,upper; std::string label; };

int main(int argc, char** argv) {
    bool use_screen=argc==2 && std::string(argv[1])=="--screen";
    if (argc>1 && !use_screen) return 4;
    std::string graph;
    int n=0;
    Integer count=0, complete=0, base_num=0;
    std::vector<Bound> leaders;
    long double smallest_start=std::numeric_limits<long double>::infinity();
    while (std::cin>>graph) {
        Network net(graph);
        if (!n) {
            n=net.n;
            for (int j=1; j<n; ++j) base_num+=(n-1)*(harmonic_denominator/j);
        }
        assert(n==net.n);
        ++count;
        long double start_screen=0;
        if (use_screen && net.screen(base_num,start_screen)) {
            smallest_start=std::min(smallest_start,start_screen);
            continue;
        }
        net.enumerate(0,0,1);
        Integer weighted=0, start_low=std::numeric_limits<Integer>::max();
        const Integer error=Integer(1)<<(n-1);
        for (int i=0;i<n;++i) {
            weighted+=net.degree[i]*net.ticks[i];
            start_low=std::min(start_low,net.ticks[i]-error);
        }
        Integer den=scale*net.volume;
        Integer margin_low=(weighted-net.volume*error)*harmonic_denominator-den*base_num;
        Integer margin_high=(weighted+net.volume*error)*harmonic_denominator-den*base_num;
        if (net.edges==n*(n-1)/2) {
            ++complete;
            assert(margin_low<=0 && margin_high>=0);
        } else {
            if (margin_low<=0) { std::cerr<<"uncertified stationary graph "<<graph<<"\n";return 2; }
            Bound b{(long double)margin_low/(den*harmonic_denominator),
                    (long double)margin_high/(den*harmonic_denominator),graph};
            if (leaders.size()<3 || b.lower<leaders.back().lower) {
                leaders.push_back(b);
                std::sort(leaders.begin(),leaders.end(),[](const Bound& a,const Bound& b){return a.lower<b.lower;});
                if (leaders.size()>3) leaders.pop_back();
            }
        }
        Integer start_margin=2*start_low*harmonic_denominator-scale*base_num;
        if (start_margin<=0) {std::cerr<<"uncertified starting graph "<<graph<<"\n";return 3;}
        smallest_start=std::min(smallest_start,(long double)start_margin/(2*scale*harmonic_denominator));
    }
    if (!count) return 1;
    std::cout<<std::setprecision(14)<<n<<'\t'<<count<<'\t'<<complete<<'\t'<<smallest_start;
    for (auto b:leaders) std::cout<<'\t'<<b.label<<'\t'<<b.lower<<'\t'<<b.upper;
    std::cout<<'\n';
}
