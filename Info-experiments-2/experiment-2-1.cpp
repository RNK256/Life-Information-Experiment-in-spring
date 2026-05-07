#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <random>
#include <algorithm>
using namespace std;

struct datasets{
    string name;
    int length;                          //塩基配列の長さ
    int line_count;                      //リード数(転写因子用)
    vector<vector<double>> oddsscore;    //オッズスコア(転写因子用)
    string nucleotide;                   //塩基配列(プロモーター用)
    vector<vector<double>> hit;          //ヒット(プロモーター用)
};

void Create_Oddsscore(vector<datasets>& trascriptions, int index, vector<double> q);

void Calculate_Hits(vector<datasets>& promoters, vector<datasets> transcriptions);

void Calculate_Threshold(vector<double> q, vector<datasets> promoters, vector<datasets> transcriptions, vector<double>& threshold);

int main(){
    vector<double> q(4, 0.0);
    double AT_rate = 7519429, GC_rate = 4637676;
    double BG_AT = (double)AT_rate/(2*(AT_rate + GC_rate));
    double BG_GC = (double)GC_rate/(2*(AT_rate + GC_rate));
    q[0] = BG_AT;
    q[1] = BG_GC;
    q[2] = BG_GC;
    q[3] = BG_AT;
    
    vector<datasets> transcriptions(8);

    vector<string> transcription_name = {"MATa1", "MATalpha2", "MCM1", "MIG1", "PHO4", "RCS1", "ROX1", "TAF"};
    for(int i = 0; i < 8; i++){
        transcriptions[i].name = transcription_name[i];
        Create_Oddsscore(transcriptions, i, q);
    }

    vector<datasets> promoters(8);
    Calculate_Hits(promoters, transcriptions);
    
    vector<double> threshold(8, 0.0);
    Calculate_Threshold(q, promoters, transcriptions, threshold);

    vector<vector<bool>> bind(8, vector<bool> (8, false));
    for(int pro = 0; pro < 8; pro++){
        for(int tra = 0; tra < 8; tra++){
            for(int start = 0; start < promoters[pro].length - transcriptions[tra].length + 1; start++){
                if(promoters[pro].hit[tra][start] > threshold[tra]){
                    bind[pro][tra] = true;
                    break;
                }
            }
        }
    }

    for(int tra = 0; tra < 8; tra++){
        cout << transcriptions[tra].name << "(配列長 " << transcriptions[tra].length << ')' << endl;
        cout << "閾値 " << threshold[tra] << endl;
        for(int pro = 0; pro < 8; pro++){
            if(bind[pro][tra]){
                cout
                << promoters[pro].name << endl;
            }
        }
        cout << endl;
    }

    return 0;
}

void Create_Oddsscore(vector<datasets>& transcriptions, int index, vector<double> q){
    ifstream ist(transcriptions[index].name);
    if(!ist){
        cerr << "Cannot open file" << endl;
        exit(1);
    }

    string s;
    getline(ist, s);
    transcriptions[index].length = s.length();
    transcriptions[index].line_count = 0;
    vector<vector<int>> frequency(4, vector<int> (transcriptions[index].length, 1));

    do{
        transcriptions[index].line_count++;
        for(int i = 0; i < transcriptions[index].length; i++){
            if(s[i] == 'A') frequency[0][i]++;
            if(s[i] == 'C') frequency[1][i]++;
            if(s[i] == 'G') frequency[2][i]++;
            if(s[i] == 'T') frequency[3][i]++;
        }
    }
    while(getline(ist, s));

    vector<vector<double>> p(4, vector<double> (transcriptions[index].length, 0.0));
    for(int i = 0; i < 4; i++){
        for(int j = 0; j < transcriptions[index].length; j++){
            p[i][j] = (double)frequency[i][j] / (transcriptions[index].line_count+4);
        }
    }

    transcriptions[index].oddsscore.resize(4, vector<double> (transcriptions[index].length));

    for(int i = 0; i < 4; i++){
        for(int j = 0; j < transcriptions[index].length; j++){
            transcriptions[index].oddsscore[i][j] = log(p[i][j] / q[i]);
        }
    }
}

void Calculate_Hits(vector<datasets>& promoters, vector<datasets> transcriptions){
    ifstream ist("promoters");
    if(!ist){
        cerr << "Cannot open file" << endl;
        exit(1);
    }

    char c;
    string s;
    int max_length = 0;
    
    for(int i = 0; i < 8; i++){
        getline(ist, s);
        s = s.substr(1);
        promoters[i].name = s;
        getline(ist, s);
        promoters[i].nucleotide = s;
        promoters[i].length = s.length();
        if(s.length() > max_length) max_length = s.length();
    }

    for(int pro = 0; pro < 8; pro++){
        promoters[pro].hit.resize(8);
        for(int tra = 0; tra < 8; tra++){
            promoters[pro].hit[tra].resize(promoters[pro].length - transcriptions[tra].length + 1);
            for(int i = 0; i < promoters[pro].length - transcriptions[tra].length + 1 ; i++){
                double temp_hit = 0.0;
                for(int j = 0; j < transcriptions[tra].length; j++){
                    if(promoters[pro].nucleotide[i+j] == 'A') temp_hit += transcriptions[tra].oddsscore[0][j];
                    if(promoters[pro].nucleotide[i+j] == 'C') temp_hit += transcriptions[tra].oddsscore[1][j];
                    if(promoters[pro].nucleotide[i+j] == 'G') temp_hit += transcriptions[tra].oddsscore[2][j];
                    if(promoters[pro].nucleotide[i+j] == 'T') temp_hit += transcriptions[tra].oddsscore[3][j];
                }
                promoters[pro].hit[tra][i] = temp_hit;
            }
        }
    }
}

void Calculate_Threshold(vector<double> q, vector<datasets> promoters, vector<datasets> transcriptions, vector<double>& threshold){
    random_device rnd;
    mt19937 mt(rnd());
    uniform_real_distribution<> dist(0.0, 1.0);

    int length_of_sample = 1000000;
    string random_nucleotide;
    for(int i = 0; i < length_of_sample; i++){
        double dist1 = dist(mt);
        if(dist1 < q[0]) random_nucleotide.push_back('A');
        else if(dist1 < q[0]+q[1]) random_nucleotide.push_back('C');
        else if(dist1 < q[0]+q[1]+q[2]) random_nucleotide.push_back('G');
        else random_nucleotide.push_back('T');
    }

    double p = 0.0000125;
    vector<double> threshold_point(8, 0.0);

    vector<vector<double>> random_hit(8);

    for(int tra = 0; tra < 8; tra++){
        random_hit[tra].resize(length_of_sample - transcriptions[tra].length + 1);

        for(int start = 0; start < length_of_sample - transcriptions[tra].length + 1; start++){
            double temp_hit = 0.0;
            for(int i = 0; i < transcriptions[tra].length; i++){
                if(random_nucleotide[start + i] == 'A') temp_hit += transcriptions[tra].oddsscore[0][i];
                if(random_nucleotide[start + i] == 'C') temp_hit += transcriptions[tra].oddsscore[1][i];
                if(random_nucleotide[start + i] == 'G') temp_hit += transcriptions[tra].oddsscore[2][i];
                if(random_nucleotide[start + i] == 'T') temp_hit += transcriptions[tra].oddsscore[3][i];
            }
            random_hit[tra][start] = temp_hit;
        }

        sort(random_hit[tra].begin(), random_hit[tra].end(), greater<int>());

        threshold_point[tra] = p * (double)(length_of_sample - transcriptions[tra].length + 1);
        threshold[tra] = random_hit[tra][threshold_point[tra]];
    }
}