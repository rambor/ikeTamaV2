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
// MRC2014 density map writer (mode 2, 32-bit float, x fastest), header only, no dependencies.
//   grid point (i,j,k) of the array sits at ((start[0]+i)*voxel, (start[1]+j)*voxel, (start[2]+k)*voxel) A.
//   The position is written twice and consistently: NXSTART/NYSTART/NZSTART (integer, used by CCP4-style readers:
//   Coot, PyMOL) and ORIGIN (float A, MRC2000/2014, used by Chimera/ChimeraX/EMAN/RELION when non-zero).
//   MAPC/MAPR/MAPS = 1/2/3, ISPG = 1 (a single 3D volume), MACHST from the host byte order.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace mrcio {

inline void writeMRC(const std::string &fn, const std::vector<double> &G, int nx, int ny, int nz,
                     const int start[3], double voxel, const std::vector<std::string> &labels = {}){
    if ((size_t)nx*ny*nz != G.size() || nx <= 0 || ny <= 0 || nz <= 0) throw std::invalid_argument("writeMRC: grid size mismatch for " + fn);
    unsigned char h[1024]; std::memset(h, 0, sizeof h);
    auto I = [&](int word, int32_t v){ std::memcpy(h + 4*(word-1), &v, 4); };     // words numbered from 1, as in the spec
    auto F = [&](int word, float v){ std::memcpy(h + 4*(word-1), &v, 4); };
    double mn = G[0], mx = G[0], sum = 0, sq = 0;
    for (double v : G){ mn = std::min(mn, v); mx = std::max(mx, v); sum += v; }
    const double mean = sum/G.size(); for (double v : G) sq += (v-mean)*(v-mean);
    I(1, nx); I(2, ny); I(3, nz); I(4, 2);                                        // NX NY NZ, MODE 2 (float32)
    I(5, start[0]); I(6, start[1]); I(7, start[2]);                               // NXSTART NYSTART NZSTART
    I(8, nx); I(9, ny); I(10, nz);                                                // MX MY MZ (sampling = voxel)
    F(11, (float)(nx*voxel)); F(12, (float)(ny*voxel)); F(13, (float)(nz*voxel)); // CELLA (A)
    F(14, 90.f); F(15, 90.f); F(16, 90.f);                                        // CELLB
    I(17, 1); I(18, 2); I(19, 3);                                                 // MAPC MAPR MAPS: x fastest
    F(20, (float)mn); F(21, (float)mx); F(22, (float)mean);                       // DMIN DMAX DMEAN
    I(23, 1); I(24, 0);                                                           // ISPG 1 (3D volume), NSYMBT
    I(28, 20140);                                                                 // NVERSION (MRC2014)
    F(50, (float)(start[0]*voxel)); F(51, (float)(start[1]*voxel)); F(52, (float)(start[2]*voxel));   // ORIGIN (A)
    std::memcpy(h + 4*52, "MAP ", 4);                                             // word 53
    const uint16_t one = 1; unsigned char little; std::memcpy(&little, &one, 1);
    h[4*53] = little ? 0x44 : 0x11; h[4*53+1] = little ? 0x44 : 0x11;             // word 54 MACHST
    F(55, (float)std::sqrt(sq/G.size()));                                         // RMS
    const int nl = (int)std::min<size_t>(10, labels.size()); I(56, nl);
    for (int l=0; l<nl; l++){ const std::string &s = labels[l]; std::memset(h + 224 + 80*l, ' ', 80); std::memcpy(h + 224 + 80*l, s.data(), std::min<size_t>(80, s.size())); }
    FILE *f = fopen(fn.c_str(), "wb"); if (!f) throw std::runtime_error("cannot write " + fn);
    bool ok = fwrite(h, 1, 1024, f) == 1024;
    std::vector<float> row(nx);
    for (size_t r=0; ok && r<(size_t)ny*nz; r++){ for (int x=0; x<nx; x++) row[x] = (float)G[r*nx + x]; ok = fwrite(row.data(), 4, nx, f) == (size_t)nx; }
    if (fclose(f) != 0 || !ok) throw std::runtime_error("error writing " + fn);
}

} // namespace mrcio
