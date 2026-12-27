#include <vector>
static int precision_mode=0;
static void apply_dd_rotation(const std::vector<double>&, const std::vector<double>&, std::vector<double>&, int);
#include "numeric.hpp"
using namespace diagtest;
static Mat carry;
// C is the ONLY persistent non-binary64 state in mode 1. At each append,
// projection and output consume its high component with the old BLAS kernels.
// Mode 2 deliberately discards the low part between appends.
static void apply_dd_rotation(const Vec& body, const Vec& edge, Vec& out, int n){
    int m=n-1;
    if(carry.n!=m || body.size()!=size_t(m*n) || edge.size()!=size_t(n))
        throw runtime_error("unanticipated core shape");
    Mat z(n);
    for(int j=0;j<n;j++){
        for(int k=0;k<m;k++){
            const dd pk=body[k+j*m];
            for(int i=0;i<m;i++) z.at(i,j)=z.at(i,j)+carry.at(i,k)*pk;
        }
        z.at(m,j)=edge[j];
    }
    out.resize(n*n);
    for(int i=0;i<n*n;i++){
        out[i]=z.a[i].x;
        if(precision_mode==2) z.a[i].y=0.;
    }
    carry=std::move(z);
}
static const string names[]{"base","carry","round"};
static vector<uint64_t> known[3];
static bool stream(Data& d,int mode,int rep,int position,ofstream& timing){
    precision_mode=mode;
    const int seed=1226, N=5700;
    Stack t; t.init(d.initial,N,"rflat");t.guard=false;t.bound=2e-12;
    carry=mode?Mat(t.nodes.at(0).C,32):Mat();
    ofstream raw;
    if(rep==-1)raw.open(names[mode]+"_trace.csv"),raw<<"n,probe,delta,projection0,first_s,last_s,low_C_norm\n"<<setprecision(17);
    auto before=perf_scope::sample(); double cstart=cpu(), start=now();
    for(int n=33;n<=200;n++){
        Stats st; Extra et;
        t.append(d.x.data()+size_t(n-1)*N,1,seed,st,et);
        if(!t.derive||t.nodes.size()!=1||st.reason!="dense_core")throw runtime_error("not forced dense");
        State w=t.expand();
        auto tag=probe(w);
        if(rep==-1){
            known[mode].push_back(tag);
            double low=0; for(auto& a:carry.a)low+=a.y*a.y;
            raw<<n<<','<<tag<<','<<Mat(w.V,n).gram().frob()<<','<<seen_p.at(0)<<','<<w.s.front()<<','<<w.s.back()<<','<<sqrt(low)<<'\n';
            if(n==200){
                ofstream state("build/"+names[mode]+".bin",ios::binary);
                for(const Vec* v:{&w.s,&w.U,&w.V,&t.B,&t.nodes.at(0).C})state.write((char*)v->data(),8*v->size());
                for(int j=0;j<n;j++)state.write((char*)(t.R.data()+t.cap*j),8*n);
                if(!state)throw runtime_error("write");
            }
        }else if(known[mode].at(n-33)!=tag)throw runtime_error("non-reproducible probe");
    }
    double elapsed=now()-start, proc=cpu()-cstart;
    bool p=perf_scope::accept(before);
    cerr<<"trial "<<rep<<" "<<names[mode]<<" "<<elapsed<<" s P="<<p<<endl;
    if(rep>=0)timing<<rep<<','<<position<<','<<names[mode]<<','<<elapsed<<','<<proc<<','<<p<<endl;
    return p;
}
int main(){
    perf_scope::prefer(); nt=1; omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
    Data d(5700,32,168,1226,"../../cross/inputs/C.bin");
    ofstream timing("times.csv");timing<<setprecision(17)<<"pair,position,mode,wall_s,cpu_s,p_only\n";
    for(int i:{0,1,2}) stream(d,i,-1,i,timing);
    // Alternate the first member after each accepted pair. Retain both times on every attempt.
    int accepted=0;
    for(int r=0;r<60 && accepted<20;r++){
        const int first=accepted%2;
        bool a=stream(d,first,r,0,timing);
        bool b=stream(d,1-first,r,1,timing);
        if(a && b)++accepted;
    }
    if(accepted<20) throw runtime_error("not enough paired performance-core measurements");
}
