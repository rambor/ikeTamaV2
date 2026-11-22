//
// Copyright 2026 Robert P. Rambo
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// MRC2014 map output (MRCWriter.h): header words, data order and position, as ChimeraX/Coot/mrcfile read them.
#include "gtest/gtest.h"
#include "TestFiles.h"
#include "../src/MRCWriter.h"
#include <cstring>
#include <fstream>
#include <iterator>

namespace {
struct MRC {
    std::vector<unsigned char> b;
    explicit MRC(const std::string &fn){ std::ifstream f(fn, std::ios::binary); b.assign(std::istreambuf_iterator<char>(f), {}); }
    int32_t i(int word) const { int32_t v; std::memcpy(&v, &b[4*(word-1)], 4); return v; }
    float f(int word) const { float v; std::memcpy(&v, &b[4*(word-1)], 4); return v; }
    float data(size_t k) const { float v; std::memcpy(&v, &b[1024 + 4*k], 4); return v; }
    std::string label(int l) const { return std::string((const char*)&b[224 + 80*l], 80); }
};
}

TEST(MRCWriterTest, headerAndDataLayout){
    const int nx = 4, ny = 3, nz = 2, start[3] = {-2, -1, 5}; const double voxel = 2.559;
    std::vector<double> G(nx*ny*nz); for (size_t k=0; k<G.size(); k++) G[k] = 0.5*k - 1.0;   // index = (z*ny + y)*nx + x
    const std::string fn = testfiles::tempPath("test_map.mrc");
    mrcio::writeMRC(fn, G, nx, ny, nz, start, voxel, {"densrefine: test map", "second label"});
    MRC m(fn);
    ASSERT_EQ(m.b.size(), 1024u + 4u*G.size());
    EXPECT_EQ(m.i(1), nx); EXPECT_EQ(m.i(2), ny); EXPECT_EQ(m.i(3), nz);
    EXPECT_EQ(m.i(4), 2);                                                      // float32
    EXPECT_EQ(m.i(5), -2); EXPECT_EQ(m.i(6), -1); EXPECT_EQ(m.i(7), 5);         // NXSTART..
    EXPECT_EQ(m.i(8), nx); EXPECT_EQ(m.i(9), ny); EXPECT_EQ(m.i(10), nz);
    EXPECT_FLOAT_EQ(m.f(11), (float)(nx*voxel)); EXPECT_FLOAT_EQ(m.f(13), (float)(nz*voxel));   // CELLA -> voxel size
    EXPECT_FLOAT_EQ(m.f(14), 90.f);
    EXPECT_EQ(m.i(17), 1); EXPECT_EQ(m.i(18), 2); EXPECT_EQ(m.i(19), 3);       // x fastest
    EXPECT_FLOAT_EQ(m.f(20), -1.0f); EXPECT_FLOAT_EQ(m.f(21), 0.5f*23 - 1.0f); EXPECT_FLOAT_EQ(m.f(22), 0.5f*11.5f - 1.0f);
    EXPECT_EQ(m.i(23), 1); EXPECT_EQ(m.i(24), 0); EXPECT_EQ(m.i(28), 20140);
    for (int k=0; k<3; k++) EXPECT_FLOAT_EQ(m.f(50+k), (float)(start[k]*voxel)) << "ORIGIN agrees with NSTART x voxel";
    EXPECT_EQ(std::string((const char*)&m.b[208], 4), "MAP ");
    EXPECT_EQ(m.b[212], 0x44); EXPECT_EQ(m.b[213], 0x44);                      // little-endian host
    EXPECT_EQ(m.i(56), 2);
    EXPECT_EQ(m.label(0).substr(0, 20), "densrefine: test map");
    for (size_t k=0; k<G.size(); k++) EXPECT_FLOAT_EQ(m.data(k), (float)G[k]);
}

TEST(MRCWriterTest, rmsIsTheStandardDeviation){
    std::vector<double> G{1, 2, 3, 4, 5, 6, 7, 8}; const int s[3] = {0, 0, 0};
    const std::string fn = testfiles::tempPath("rms.mrc"); mrcio::writeMRC(fn, G, 2, 2, 2, s, 1.0);
    MRC m(fn); EXPECT_NEAR(m.f(55), std::sqrt(5.25), 1e-6); EXPECT_EQ(m.i(56), 0);
}

TEST(MRCWriterTest, sizeMismatchThrows){
    const int s[3] = {0, 0, 0};
    EXPECT_THROW(mrcio::writeMRC(testfiles::tempPath("bad.mrc"), std::vector<double>(7), 2, 2, 2, s, 1.0), std::invalid_argument);
}
