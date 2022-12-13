//
// Created by jiahao on 22-11-7.
//

#include <algorithm>

#include "lightidx.h"

using namespace::std;

lightidx::lightidx(){
    light_idx.clear();
}

lightidx::~lightidx() {
    light_idx.clear();
    unordered_map<int,vector<ram_info>>().swap(light_idx);
}

void lightidx::InsertRamInfo(int& objID, int &curk, int &cellID, long long &pos, long long& offset) {
    ram_info tmp;
    tmp.curk=curk;
    tmp.cellID=cellID;
    tmp.pos=pos;
    tmp.offset=offset;
    auto it=light_idx.find(objID);
    if (it==light_idx.end()){
        vector<ram_info> tmp_list={tmp};
        light_idx.insert({objID, tmp_list});
        tmp_list.clear();
        vector<ram_info>().swap(tmp_list);
    }
    else {
        it->second.emplace_back(tmp);
    }
}

void lightidx::WriteToDisk(std::fstream &log, std::string lightidxfile) {
    ofstream idxout(lightidxfile);
    int total_obj=light_idx.size();
    idxout.write((char*) & total_obj, sizeof(int));
    for (auto it:light_idx){
        int objID=it.first;
        idxout.write((char*)&objID, sizeof(int));
        int size=it.second.size();
        idxout.write((char*)&size, sizeof(int));
        for (int i=0;i<size;i++){
            idxout.write((char*) & it.second[i].curk, sizeof(int));
            idxout.write((char*) & it.second[i].cellID, sizeof(int));
            idxout.write((char*) & it.second[i].pos, sizeof(long long));
            idxout.write((char*) & it.second[i].offset, sizeof(long long));
            //idxout.write((char*)& it.second[i].topk[0],sizeof(int)*it.second[i].curk);
        }
    }
    idxout.close();
}

void lightidx::ReadFromDisk(std::fstream &log, std::ifstream& idxin) {
    int total_obj;
    idxin.read((char*) &total_obj,sizeof(int));
    for (int i=0;i<total_obj;i++){
        int objID;
        idxin.read((char*) &objID,sizeof(int));
        vector<ram_info> tmp;
        tmp.clear();
        int size;
        idxin.read((char*)&size,sizeof(int));
        for (int j=0;j<size;j++){
            ram_info tmp_raminfo;
            int curk;
            idxin.read((char*)&curk,sizeof(int));
            int cellID;
            idxin.read((char*)&cellID,sizeof(int));
            long long pos;
            idxin.read((char*)&pos,sizeof(long long));
            long long offset;
            idxin.read((char*)&offset,sizeof(long long));
            tmp_raminfo.curk=curk;
            tmp_raminfo.cellID=cellID;
            tmp_raminfo.pos=pos;
            tmp_raminfo.offset=offset;
            tmp.emplace_back(tmp_raminfo);
        }
        light_idx.insert({objID,tmp});
    }
    idxin.close();
}

bool lightidx::compare_func(ram_info x, ram_info y){
    return x.cellID<y.cellID;
}

void lightidx::Get_disk_address(int k) {
    for (int kk=0;kk<=k;kk++){
        vector<ram_info> address_level;
        for (auto it:light_idx){
            for (auto itt:it.second){
                if (itt.curk==kk) address_level.emplace_back(itt);
            }
        }
        sort(address_level.begin(),address_level.end(),compare_func);
        disk_address.emplace_back(vector<ram_info>());
        for (auto it:address_level){
            disk_address[kk].emplace_back(it);
        }
    }
    return;
}
