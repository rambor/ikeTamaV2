//
// Copyright 2020 Robert P. Rambo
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
//

#include <support.hpp>
#include "gtest/gtest.h"
#include "../src/PointSetModel.cpp"

class ModelTest : public ::testing::Test {


public:
    PointSetModel standardRectangularModel;

    ModelTest() : ::testing::Test(),
                  standardRectangularModel(4.13, 50, 60, 65){
    }
};



TEST_F(ModelTest, testGetKey){
    ASSERT_EQ(standardRectangularModel.getZaxis(), 65);
    ASSERT_EQ(standardRectangularModel.getYaxis(), 60);
    ASSERT_EQ(standardRectangularModel.getXaxis(), 50);
}

TEST_F(ModelTest, getNeighborCutoff){
    ASSERT_NEAR(standardRectangularModel.getNeighborCutOffLimit(), 2.001f*4.13, 0.01);
}



TEST_F(ModelTest, getBeadVolume){
    float radius = 4.13f;
    ASSERT_NEAR(standardRectangularModel.getBeadVolume(), (4.0f/3.0f*radius*radius*radius*M_PI), 0.01); // 4/3*PI*r^3)
}

TEST_F(ModelTest, getSymmetry){
    std::string text = "C1";
    ASSERT_STREQ(standardRectangularModel.getSymmetry().c_str(), text.c_str());
}

TEST_F(ModelTest, checkSymmetrySetter){
    std::string cstring = "C";

    standardRectangularModel.setSymmetryParameters("C2");
    ASSERT_STREQ(standardRectangularModel.getSymmetryGroup().c_str(), cstring.c_str());
    ASSERT_EQ(standardRectangularModel.getSymmetryIndex(), 2);
    ASSERT_EQ(standardRectangularModel.getNumberOfSubUnits(), 2);

    auto totalSubUnits = standardRectangularModel.getNumberOfSubUnits();
    auto pCos = standardRectangularModel.getSubUnitAnglesCos();
    auto pSin = standardRectangularModel.getSubUnitAnglesSin();

    // check angles
    double angle = M_PI*2.0d/(double)standardRectangularModel.getSymmetryIndex();
    ASSERT_EQ(pCos[0], 1.0f);
    ASSERT_EQ(pSin[0], 0.0f);
    ASSERT_EQ(pCos[1], (float)std::cos(angle));
    ASSERT_EQ(pSin[1], (float)std::sin(angle));


    PointSetModel d2Model(4.13, 150, 150, 165);
    cstring = "D";
    d2Model.setSymmetryParameters("D2");
    ASSERT_STREQ(d2Model.getSymmetryGroup().c_str(), cstring.c_str());
    ASSERT_EQ(d2Model.getSymmetryIndex(), 2);
    ASSERT_EQ(d2Model.getNumberOfSubUnits(), 4);
}

TEST_F(ModelTest, checkBasicConstructor){
    float radius = 3.75f;
    PointSetModel basic(150, radius);
    std::string text = "C1";
    ASSERT_STREQ(basic.getSymmetry().c_str(), text.c_str());
    ASSERT_NEAR(basic.getBeadVolume(), (4.0f/3.0f*radius*radius*radius*M_PI), 0.01); // 4/3*PI*r^3)

    unsigned int number_of_beads = basic.getTotalNumberOfBeadsInUniverse();
    unsigned long int totalDistances = ( ((unsigned long int)number_of_beads*(number_of_beads-1)) / 2);
    ASSERT_EQ(basic.getTotalDistances(), totalDistances);
}


// largest bin of a universe: the longest bead-bead distance (stored bins), or the diameter of its bounding sphere
// about the centroid (direct mode, bins computed on the fly) - as PointSetModel::populateBins
static unsigned short expectedMaxBin(PointSetModel &m, PofRData &pr){
    const unsigned int n = m.getTotalNumberOfBeadsInUniverse(); vector3 c(0,0,0);
    for (unsigned int i=0; i<n; i++) c += m.getBead(i)->getVec();
    c = c*(1.0f/(float)n); float r2 = 0;
    for (unsigned int i=0; i<n; i++) r2 = std::max(r2, (m.getBead(i)->getVec() - c).length());
    if (m.isUseDirectMethod()) return pr.convertToBin(2.0f*r2);
    std::vector<unsigned int> outer;                      // the longest distance joins two beads near the surface
    for (unsigned int i=0; i<n; i++) if ((m.getBead(i)->getVec() - c).length() > r2 - 4.0f*m.getBeadRadius()) outer.push_back(i);
    float dmax = 0;
    for (size_t a=0; a<outer.size(); a++) for (size_t b=a+1; b<outer.size(); b++)
        dmax = std::max(dmax, (m.getBead(outer[a])->getVec() - m.getBead(outer[b])->getVec()).length());
    return pr.convertToBin(dmax);
}

TEST_F(ModelTest, checkConvertToBin){

    PofRData ribo( tests::fixture_files("30S_0p22_pr.dat"), false);
    float bead_radius =  (float)(ribo.getBinWidth()/2.0f);
    PointSetModel model(ribo.getDmax()*1.2, bead_radius);
    // pModel->populateBins(pData)
    unsigned short int maxbin = model.populateBins(&ribo);
    // largest bin based on data and size of universe (radius 0.6124 x search space + 2 beads: 29 for 30S;
    // the old value 22 predates that universe size)
    ASSERT_EQ(maxbin, expectedMaxBin(model, ribo));
    EXPECT_EQ(maxbin, 29);
}