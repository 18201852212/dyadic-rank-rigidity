// Astra, 2026-12-30. C++17: g++ -O3 -std=c++17 equality.cpp -o check
// Exhaustive active submatrix test, k=2, cost <=6. All tested moduli are small.
// Adapted from Sol's odd-pivot reduction. No assertion depends on NDEBUG.
#include <array>
#include <cstdlib>
#include <iostream>
using namespace std;
using Matrix = array<array<int,8>,8>;
int drop(Matrix A, int n, int a, int m) {
    for(int i=0;i<n;++i) for(int j=0;j<n;++j)
        A[i][j]=(m+(i==j?a:0)-A[i][j])%m;
    for(int r=0;r<n;) {
        if(m==1) return n-r;
        int u=-1,v=-1;
        for(int i=r;i<n && u<0;++i) for(int j=r;j<n;++j)
            if(A[i][j]%2){u=i;v=j;break;}
        if(u<0){
            for(int i=r;i<n;++i) for(int j=r;j<n;++j) A[i][j]/=2;
            m/=2;
            continue;
        }
        swap(A[r],A[u]);
        for(int i=r;i<n;++i) swap(A[i][r],A[i][v]);
        int inv=1;
        while((inv*A[r][r])%m!=1) inv+=2;
        for(int i=r+1;i<n;++i){
            int t=(A[i][r]*inv)%m;
            for(int j=r+1;j<n;++j) A[i][j]=(A[i][j]+m*m-t*A[r][j])%m;
        }
        ++r;
    }
    return 0;
}
struct Check {
    int t,a,M;
    long long seen=0,passed=0,shared=0,separate=0;
    Matrix F{};
    void require(bool b) const {
        if(b) return;
        cerr<<"Unexpected configuration t="<<t<<" a="<<a<<" M="<<M<<"\n";
        for(auto row:F){for(int x:row) cerr<<x<<" "; cerr<<"\n";}
        exit(1);
    }
    void test(){
        ++seen;
        if(drop(F,t,a,M)<2) return;
        ++passed;
        require(t==6);
        int next[6],in[6]={},end[2],ends=0,starts=0;
        for(int i=0;i<t;++i){
            next[i]=-1;
            for(int j=0;j<t;++j) if(F[i][j]){
                require(abs(F[i][j])==1 && next[i]==-1);
                next[i]=j;
                require(++in[j]==1);
            }
            if(next[i]<0){require(ends<2);end[ends++]=i;}
        }
        require(ends==2);
        for(int i=0;i<t;++i) if(!in[i]){
            ++starts;
            int x=next[i]; require(x>=0);
            int y=next[x]; require(y>=0 && next[y]<0);
        }
        require(starts==2);
        // Only two non-active columns at most can be used, up to simultaneous relabelling.
        for(int split:{0,1}) for(int s:{-1,1}) for(int z:{-1,1}){
            F[end[0]][6]=s; F[end[1]][6+split]=z;
            bool ok=drop(F,7+split,a,a*M)>=2;
            if(ok) (split?separate:shared)++;
            require(ok==(split==1 && M<=a*a*a));
            F[end[0]][6]=0; F[end[1]][6+split]=0;
        }
    }
    // A row zero inside the active submatrix needs at least one external unit.
    void visit(int i,int j,int sum,int row){
        if(i==t){test();return;}
        int cap=6-sum-(t-i-1);
        if(j==t){visit(i+1,0,sum+(row?row:1),0);return;}
        for(int v=-2;v<=2;++v) if(row+v*v<=cap){
            F[i][j]=v;
            visit(i,j+1,sum,row+v*v);
        }
        F[i][j]=0;
    }
};
int main(){
    for(auto [b,q]:{pair{1,3},pair{2,5},pair{2,6},pair{2,7}}){
        for(int t=2;t<=6;++t){
            Check s{t,1<<b,1<<q};
            s.visit(0,0,0,0);
            s.require(s.passed==(t==6 && q<=3*b?5760:0));
            cout<<"b="<<b<<" q="<<q<<" t="<<t<<" scanned="<<s.seen<<" pass_mod_M="<<s.passed
                <<" shared_ok="<<s.shared<<" distinct_ok="<<s.separate<<endl;
        }
    }
    cout<<"ALL PASS\n";
}
