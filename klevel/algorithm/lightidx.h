//
// Created by jiahao on 22-11-7.
//

#ifndef K_LEVEL_LIGHTIDX_H
#define K_LEVEL_LIGHTIDX_H

#include <iostream>
#include <fstream>
#include <vector>
#include <unordered_map>

using namespace::std;

class lightidx {
public:
    struct ram_info{
        int curk;
        int cellID;
        long long pos;
    };
    string fullidxfile;
    unordered_map<int, vector<ram_info>> light_idx;
    vector<vector<long long>> disk_address;

    lightidx();
    ~lightidx();
    void InsertRamInfo(int& objID, int& curk, int& cellID, long long& pos);
    void WriteToDisk(fstream& log, string lightidxfile);
    void ReadFromDisk(fstream& log, ifstream& idxin);
    void Get_disk_address(int k);
};


#endif //K_LEVEL_LIGHTIDX_H
