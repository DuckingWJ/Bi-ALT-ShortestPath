#include <bits/stdc++.h>
using namespace std;

const int INF = 0x3f3f3f3f;
int n, m;
vector<int> depthF, depthB;
int d, cnt;
struct Arrow
{
    int v, w;
};
vector<vector<Arrow>> adj_list, rev_adj_list; // 正向
vector<int> gF, gB;
vector<vector<int>> dist_to_landmark, dist_from_landmark;
vector<int> vis;
vector<int> landmark;
vector<int> path[2];

double b_star()
{
    double l = 0.0, r = max(2.0, pow((double)cnt, 1.0 / d)), b = (l + r) / 2.0;
    while (r - l > 0.01)
    {
        double sum = 1.0;
        double cur = 1.0;
        for (int i = 1; i <= d; ++i)
        {
            cur *= b;
            sum += cur;
        }
        if (sum < (double)cnt)
            l = b;
        else
            r = b;
        b = (l + r) / 2.0;
    }
    return b;
}

int h(int x, int t)
{
    int res = 0;
    for (int i = 0; i < landmark.size(); ++i)
    {
        if (dist_from_landmark[i][x] != INF && dist_from_landmark[i][t] != INF)
            res = max(res, dist_from_landmark[i][t] - dist_from_landmark[i][x]);
        if (dist_to_landmark[i][x] != INF && dist_to_landmark[i][t] != INF)
            res = max(res, dist_to_landmark[i][x] - dist_to_landmark[i][t]);
    }
    return res;
}

int f2(int x, int t, int dir)
{
    if (dir == 0)
        return max(2 * gF[x], gF[x] + h(x, t));
    else
        return max(2 * gB[x], gB[x] + h(x, t));
}

tuple<int, int> Bi_ALT(int s, int t)
{
    //
    depthF.assign(n, 0);
    depthB.assign(n, 0);
    d = cnt = 0;
    //
    path[0].assign(n, -1);
    path[1].assign(n, -1);
    //
    int res = INF;
    gF = gB = vector<int>(n, INF);
    priority_queue<tuple<int, int, int>, vector<tuple<int, int, int>>, greater<tuple<int, int, int>>> pq;
    gF[s] = 0, gB[t] = 0;
    pq.push({f2(s, t, 0), s, 0}), pq.push({f2(t, s, 1), t, 1});
    while (!pq.empty())
    {
        auto [f, u, dir] = pq.top();
        pq.pop();
        // admissable check
        if (res > gF[u] + gB[u])
            res = gF[u] + gB[u], d = depthF[u] + depthB[u];
        // search
        if (dir == 0)
            for (auto &arrow : adj_list[u])
            {
                int v = arrow.v, w = arrow.w;
                if (gF[v] > gF[u] + w)
                    gF[v] = gF[u] + w, pq.push({f2(v, t, 0), v, 0}), path[0][v] = u, depthF[v] = depthF[u] + 1, cnt++;
            }
        else
            for (auto &arrow : rev_adj_list[u])
            {
                int v = arrow.v, w = arrow.w;
                if (gB[v] > gB[u] + w)
                    gB[v] = gB[u] + w, pq.push({f2(v, s, 1), v, 1}), path[1][v] = u, depthB[v] = depthB[u] + 1, cnt++;
            }
        //
        if (pq.empty() || res <= get<0>(pq.top()))
            return {res, u};
    }
    return {res, -1}; // if no path is found
}

int main()
{
    string filename;
    cout << "Please enter csv filename: ";
    cin >> filename;

    auto read_graph = [&](const string &name) -> bool
    {
        ifstream fin(name);
        if (!fin.is_open())
            return false;

        string line, token;
        if (!getline(fin, line))
            return false;

        stringstream header(line);
        getline(header, token, ',');
        n = stoi(token);
        getline(header, token, ',');
        m = stoi(token);

        adj_list.assign(n, {});
        rev_adj_list.assign(n, {});

        for (int i = 0; i < m && getline(fin, line); ++i)
        {
            stringstream row(line);
            int u, v, w;
            getline(row, token, ',');
            u = stoi(token);
            getline(row, token, ',');
            v = stoi(token);
            getline(row, token, ',');
            w = stoi(token);
            adj_list[u].push_back({v, w});
            rev_adj_list[v].push_back({u, w});
        }
        return true;
    };

    if (!read_graph(filename))
    {
        cerr << "Failed to read graph from " << filename << "\n";
        return 1;
    }

    // choose landmarks
    int k = log2(n);
    landmark.resize(k);
    for (int i = 0; i < k; ++i)
        landmark[i] = rand() % n;

    // dijkstra to each landmark
    dist_to_landmark.assign(k, vector<int>(n, INF)), dist_from_landmark.assign(k, vector<int>(n, INF));
    for (int i = 0; i < k; ++i)
    {
        // Dijkstra to compute dist_to_landmark
        priority_queue<pair<int, int>, vector<pair<int, int>>, greater<pair<int, int>>> pq;
        dist_to_landmark[i][landmark[i]] = 0, pq.push({0, landmark[i]});
        while (!pq.empty())
        {
            auto [d, u] = pq.top();
            pq.pop();
            for (auto &arrow : rev_adj_list[u])
            {
                int v = arrow.v, w = arrow.w;
                if (dist_to_landmark[i][v] > d + w)
                    dist_to_landmark[i][v] = d + w, pq.push({dist_to_landmark[i][v], v});
            }
        }
        pq = priority_queue<pair<int, int>, vector<pair<int, int>>, greater<pair<int, int>>>();
        dist_from_landmark[i][landmark[i]] = 0, pq.push({0, landmark[i]});
        while (!pq.empty())
        {
            auto [d, u] = pq.top();
            pq.pop();
            for (auto &arrow : adj_list[u])
            {
                int v = arrow.v, w = arrow.w;
                if (dist_from_landmark[i][v] > d + w)
                    dist_from_landmark[i][v] = d + w, pq.push({dist_from_landmark[i][v], v});
            }
        }
    }
    // main query
    int s = 0, t = 0;
    cout << "Please enter source and target vertices (0-based index), quit with negative numbers: ";
    while (cin >> s >> t && s >= 0 && t >= 0)
    {
        // Bi-ALT
        auto [shortest_distance, mid] = Bi_ALT(s, t);

        // print result
        if (shortest_distance == INF)
            cout << "No path from " << s << " to " << t << endl;
        else
        {
            cout << "Shortest distance from " << s << " to " << t << ": " << shortest_distance << endl;

            vector<int> fpath, bpath;
            for (int u = mid; u != -1; u = path[0][u])
                fpath.push_back(u);
            for (int u = path[1][mid]; u != -1; u = path[1][u])
                bpath.push_back(u);
            reverse(fpath.begin(), fpath.end());
            cout << "Path: ";
            for (int u : fpath)
                cout << u << " ";
            for (int u : bpath)
                cout << u << " ";
            cout << endl;

            cout << "Depth: " << d << endl
                 << "Count: " << cnt << endl
                 << "Meeting vertex: " << mid << endl
                 << "b-star: " << b_star() << endl;
        }
    }
    //
    return 0;
}
