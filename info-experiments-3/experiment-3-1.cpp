//深さ1の決定木
#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <numeric>
#include <algorithm>
#include <random>
#define NUM_FEATURES 53
#define NUM_SEQS 10000
using namespace std;

struct TreeNode{
    int feature_id;
    double threshold;
    int left_class_id;
    int right_class_id;
};

void LoadSolubilityFile(string filename, vector<string>& feature_name, vector<vector<double>>& dataset, vector<int>& labels);

void DivideDataset(vector<vector<double>> dataset, vector<int> labels, vector<vector<double>>& training_dataset,
                   vector<int>& training_labels, vector<vector<double>>& test_dataset, vector<int>& test_labels, double test_ratio);

void Evaluation(TreeNode decision_tree, vector<vector<double>> test_dataset, vector<int> test_labels);

void TrainDecisionNode(vector<vector<double>> training_dataset, vector<int> training_labels, TreeNode& decision_tree);

int main(){
    vector<string> feature_name(NUM_FEATURES);
    vector<vector<double>> dataset(NUM_SEQS, vector<double> (NUM_FEATURES));
    vector<int> labels(NUM_SEQS);

    LoadSolubilityFile("protein_solubility_dataset.txt", feature_name, dataset, labels);

    vector<vector<double>> training_dataset;
    vector<int> training_labels;
    vector<vector<double>> test_dataset;
    vector<int> test_labels;
    double test_ratio = 0.2;

    training_dataset.resize(NUM_SEQS * (1.0 - test_ratio), vector<double> (NUM_FEATURES));
    training_labels.resize(NUM_SEQS * (1.0 - test_ratio));
    test_dataset.resize(NUM_SEQS * test_ratio, vector<double> (NUM_FEATURES));
    test_labels.resize(NUM_SEQS * test_ratio);

    DivideDataset(dataset, labels, training_dataset, training_labels, test_dataset, test_labels, test_ratio);

    TreeNode decision_tree;
    TrainDecisionNode(training_dataset, training_labels, decision_tree);
    
    Evaluation(decision_tree, test_dataset, test_labels);
    
    return 0;
}

void LoadSolubilityFile(string filename, vector<string>& feature_name, vector<vector<double>>& dataset, vector<int>& labels){
    ifstream ifs(filename);
    if(!ifs){
        cerr << "Cannot open file" << endl;
        exit(1);
    }

    string s;
    ifs >> s; //id
    for(int i = 0; i < NUM_FEATURES; i++){
        ifs >> feature_name[i];
    }
    ifs >> s; //label

    for(int i = 0; i < NUM_SEQS; i++){
        ifs >> s; //protainN
        for(int j = 0; j < NUM_FEATURES; j++){
            ifs >> dataset[i][j];
        }
        ifs >> labels[i];
    }
}

void DivideDataset(vector<vector<double>> dataset, vector<int> labels, vector<vector<double>>& training_dataset, vector<int>& training_labels, vector<vector<double>>& test_dataset, vector<int>& test_labels, double test_ratio){
    vector<int> index(NUM_SEQS, 0);
    iota(index.begin(), index.end(), 0);

    mt19937 mt(0);
    shuffle(index.begin(), index.end(), mt);

    for(int i = 0; i < NUM_SEQS * test_ratio; i++){
        for(int j = 0; j < NUM_FEATURES; j++){
            test_dataset[i][j] = dataset[index[i]][j];
            test_labels[i] = labels[index[i]];
        }
    }

    for(int i = 0; i < NUM_SEQS * (1.0 - test_ratio); i++){
        for(int j = 0; j < NUM_FEATURES; j++){
            training_dataset[i][j] = dataset[index[NUM_SEQS * test_ratio + i]][j];
            training_labels[i] = labels[index[NUM_SEQS * test_ratio + i]];
        }
    }
}

void Evaluation(TreeNode decision_tree, vector<vector<double>> test_dataset, vector<int> test_labels){
    int TP = 0, FP = 0, FN = 0, TN = 0;
    int prediction;

    for(int i = 0; i < test_labels.size(); i++){
        if(test_dataset[i][decision_tree.feature_id] <= decision_tree.threshold) prediction = decision_tree.left_class_id;
        else prediction = decision_tree.right_class_id;

        if(prediction == 1){
            if(test_labels[i] == 1) TP++;
            else FP++;
        }
        else{
            if(test_labels[i] == 1) FN++;
            else TN++;
        }
    }

    double Accuracy = (double)(TP + TN) / (TP + FP + FN + TN);
    double Precision = (double)TP / (TP + FP);
    double Recall = (double)TP / (TP + FN);
    double F = (2 * Precision * Recall) / (Recall + Precision);
    
    cout
    << "正解率: " << Accuracy << endl
    << "精度: " << Precision << endl
    << "感度: " << Recall << endl
    << "F値: " << F << endl;
}

void TrainDecisionNode(vector<vector<double>> training_dataset, vector<int> training_labels, TreeNode& decision_tree){
    double G_min = 1;
    double N = training_dataset.size();

    for(int i = 0; i < NUM_FEATURES; i++){
        vector<double> v(N);
        for(int j = 0; j < N; j++){
            v[j] = training_dataset[j][i];
        }
        sort(v.begin(), v.end());

        double threshold;
        for(int j = 0; j < 99; j++){
            threshold = v[N * ((double)(j+1)/100.0)];
            double Nl = 0.0, Nr = 0.0, Gl, Gr, pl = 0.0, pr = 0.0;
            for(int k = 0; k < N; k++){
                if(training_dataset[k][i] <= threshold){
                    Nl++;
                    if(training_labels[k] == 1) pl++;
                }
                else{
                    Nr++;
                    if(training_labels[k] == 1) pr++;
                }
            }
            pl = pl / Nl;
            pr = pr / Nr;
            Gl = 2.0 * pl * (1.0 - pl);
            Gr = 2.0 * pr * (1.0 - pr);

            double G = (((Nl * Gl) + (Nr * Gr)) / N);
            if(G < G_min){
                G_min = G;
                decision_tree.feature_id = i;
                decision_tree.threshold = threshold;
                if(pl > 0.5) decision_tree.left_class_id = 1;
                else decision_tree.left_class_id = 0;
                if(pr > 0.5) decision_tree.right_class_id = 1;
                else decision_tree.right_class_id = 0;
            }
        }
    }
}