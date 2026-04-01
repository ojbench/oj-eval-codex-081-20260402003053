#include <bits/stdc++.h>
using namespace std;

struct Dinic {
    struct Edge { int to; int cap; int rev; };
    int N;
    vector<vector<Edge>> G;
    vector<int> level, it;
    Dinic(int n=0){init(n);}    
    void init(int n){ N=n; G.assign(N+1,{}); }
    void addEdge(int u,int v,int c){
        Edge a{v,c,(int)G[v].size()};
        Edge b{u,0,(int)G[u].size()};
        G[u].push_back(a); G[v].push_back(b);
    }
    bool bfs(int s,int t){
        level.assign(N+1,-1);
        queue<int> q; level[s]=0; q.push(s);
        while(!q.empty()){
            int u=q.front(); q.pop();
            for(auto &e:G[u]) if(e.cap>0 && level[e.to]==-1){
                level[e.to]=level[u]+1; q.push(e.to);
            }
        }
        return level[t]!=-1;
    }
    int dfs(int u,int t,int f){
        if(u==t) return f;
        for(int &i=it[u]; i<(int)G[u].size(); ++i){
            Edge &e=G[u][i];
            if(e.cap>0 && level[e.to]==level[u]+1){
                int ret = dfs(e.to,t,min(f,e.cap));
                if(ret>0){
                    e.cap-=ret; G[e.to][e.rev].cap+=ret; return ret;
                }
            }
        }
        return 0;
    }
    long long maxflow(int s,int t){
        long long flow=0; const int INF=1e9;
        while(bfs(s,t)){
            it.assign(N+1,0);
            int f; while((f=dfs(s,t,INF))>0) flow+=f;
        }
        return flow;
    }
    void mincut_reachable(int s, vector<int>& vis){
        vis.assign(N+1,0);
        queue<int> q; q.push(s); vis[s]=1;
        while(!q.empty()){
            int u=q.front(); q.pop();
            for(auto &e:G[u]) if(e.cap>0 && !vis[e.to]){
                vis[e.to]=1; q.push(e.to);
            }
        }
    }
};

// Build Gomory-Hu tree for undirected unit-capacity graph (0-based indices)
// Returns parent array par (par[0]=0) and cut value cap[i] between i and par[i]
pair<vector<int>, vector<int>> gomory_hu_0(int n, const vector<pair<int,int>>& edges){
    vector<int> par(n,0), cap(n,0);
    Dinic din(n);
    auto build_graph = [&](){
        din.init(n);
        for(auto &e: edges){
            int u=e.first, v=e.second;
            din.addEdge(u,v,1);
            din.addEdge(v,u,1);
        }
    };
    for(int s=1; s<n; ++s){
        int t = par[s];
        build_graph();
        int flow = (int)din.maxflow(s, t);
        cap[s] = flow;
        vector<int> vis; din.mincut_reachable(s, vis);
        for(int v=0; v<n; ++v){
            if(v!=s && par[v]==t && vis[v]) par[v]=s;
        }
        if(vis[t]){
            par[s] = par[t];
            par[t] = s;
            cap[s] = cap[t];
            cap[t] = flow;
        }
    }
    return {par, cap};
}

int main(){
    ios::sync_with_stdio(false); cin.tie(nullptr);
    int n,m; if(!(cin>>n>>m)) return 0;
    vector<pair<int,int>> edges; edges.reserve(m);
    vector<int> deg(n+1,0);
    for(int i=0;i<m;i++){
        int a,b; cin>>a>>b; if(a==b) continue;
        // switch to 0-based
        --a; --b;
        edges.emplace_back(a,b);
        deg[a+1]++; deg[b+1]++;
    }

    if(n<=1){ cout<<0<<"\n"; return 0; }

    auto [par, cutw] = gomory_hu_0(n, edges);

    // Build edge list of GH tree: (weight, u, v)
    struct E{int w,u,v;};
    vector<E> es; es.reserve(n-1);
    for(int v=1; v<n; ++v){ es.push_back({cutw[v], par[v], v}); }
    sort(es.begin(), es.end(), [](const E& a, const E& b){ return a.w > b.w; });
    // DSU to accumulate sum over all pairs: process edges in descending order
    vector<int> dsu(n); iota(dsu.begin(), dsu.end(), 0);
    vector<int> compSize(n,1);
    function<int(int)> findp = [&](int x){ return dsu[x]==x?x:dsu[x]=findp(dsu[x]); };
    long long ans=0;
    for(auto &e: es){
        int x=findp(e.u), y=findp(e.v);
        if(x==y) continue;
        ans += 1LL * e.w * compSize[x] * compSize[y];
        if(compSize[x] < compSize[y]) swap(x,y);
        dsu[y]=x; compSize[x]+=compSize[y];
    }
    cout<<ans<<"\n";
    return 0;
}
