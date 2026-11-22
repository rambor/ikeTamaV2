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
// src/CommandLine.h, the replacement of boost::program_options used by main.cpp. Same option table shapes as main.cpp;
// the expected results are those of boost::program_options 1.83 (compared on 59 command lines), except that a negative
// number for an unsigned option is an error (Boost wrapped it).
#include "gtest/gtest.h"
#include "../src/CommandLine.h"
#include <sstream>
#include <string>
#include <vector>

namespace po = cli;

namespace {
struct Args {
    std::vector<std::string> datFiles; std::string sym, prefix, seedFile; unsigned int multiple = 37, neighborContactMin = 4;
    float alpha = 0.43f, beta = 0.1f, mu = 0.01f, lambda = 0.1f, massKDa = 0, xaxis = 0; bool refine = false, cemap = false, fast = false, useCylinder = false;
    po::options_description desc{"usage"};
    po::variables_map vm;
    Args(){
        desc.add_options()
                ("help,h", "Print help messages")
                ("dat", po::value<std::vector<std::string> >(&datFiles), "dat files")
                ("sym,o", po::value<std::string>(&sym)->default_value("C1"), "symmetry")
                ("ccmultiple,c", po::value<unsigned int>(&multiple)->default_value(37), "steps")
                ("alpha", po::value<float>(&alpha)->default_value(alpha), "alpha")
                ("beta", po::value<float>(&beta)->default_value(beta), "beta")
                ("lambda,l", po::value<float>(&lambda), "lambda")
                ("mu,m", po::value<float>(&mu)->default_value(mu), "mu")
                ("neighborContactMin,m", po::value<unsigned int>(&neighborContactMin)->default_value(neighborContactMin), "contacts")
                ("nametag,p", po::value<std::string>(&prefix)->default_value("run"), "prefix")
                ("seed", po::value<std::string>(&seedFile), "seed model")
                ("refine,f", po::bool_switch(&refine), "refine")
                ("direct,d", po::bool_switch(&fast), "direct")
                ("cemap", po::bool_switch(&cemap), "map")
                ("cylinder", po::value<bool>(&useCylinder), "cylinder")
                ("xaxis,x", po::value<float>(&xaxis), "x axis")
                ("mass", po::value<float>(&massKDa), "mass");
    }
    void parse(std::vector<std::string> a){
        std::vector<const char *> argv{"ikeTama"}; for (auto &s : a) argv.push_back(s.c_str());
        po::positional_options_description pos; pos.add("dat", 1);
        po::store(po::command_line_parser((int)argv.size(), argv.data()).options(desc).positional(pos).run(), vm);
        po::notify(vm);
    }
};
}

TEST(CommandLineTest, defaultsAreAppliedAndCounted){
    Args a; a.parse({"file_pr.dat"});
    EXPECT_EQ(a.datFiles, std::vector<std::string>{"file_pr.dat"});
    EXPECT_EQ(a.sym, "C1"); EXPECT_EQ(a.prefix, "run"); EXPECT_EQ(a.multiple, 37u);
    EXPECT_EQ(a.vm.count("sym"), 1u);            // Boost counts defaulted values
    EXPECT_EQ(a.vm.count("refine"), 1u);         // bool_switch defaults to false
    EXPECT_EQ(a.vm.count("seed"), 0u); EXPECT_EQ(a.vm.count("mass"), 0u); EXPECT_EQ(a.vm.count("help"), 0u);
    EXPECT_FALSE(a.vm["refine"].as<bool>());
    EXPECT_FLOAT_EQ(a.lambda, 0.1f);             // no default: the variable keeps its value
    EXPECT_FALSE(a.vm["dat"].empty());
}

TEST(CommandLineTest, longShortAndEqualsForms){
    Args a; a.parse({"a_pr.dat", "--sym=D2", "-c3", "-p", "run_1", "--beta", "0.01", "-x", "100.5"});
    EXPECT_EQ(a.sym, "D2"); EXPECT_EQ(a.multiple, 3u); EXPECT_EQ(a.prefix, "run_1"); EXPECT_FLOAT_EQ(a.beta, 0.01f); EXPECT_FLOAT_EQ(a.xaxis, 100.5f);
    Args b; b.parse({"a_pr.dat", "-oD7"}); EXPECT_EQ(b.sym, "D7");
}

TEST(CommandLineTest, switchesAndGroupedSwitches){
    Args a; a.parse({"a_pr.dat", "--refine", "--cemap"}); EXPECT_TRUE(a.refine); EXPECT_TRUE(a.cemap); EXPECT_TRUE(a.vm["cemap"].as<bool>());
    Args b; b.parse({"a_pr.dat", "-df"}); EXPECT_TRUE(b.fast); EXPECT_TRUE(b.refine);
    Args c; c.parse({"a_pr.dat", "-fdc", "3"}); EXPECT_TRUE(c.fast); EXPECT_EQ(c.multiple, 3u);
    Args d; EXPECT_THROW(d.parse({"a_pr.dat", "--refine=1"}), po::error);   // a switch takes no value
}

TEST(CommandLineTest, uniquePrefixesOfLongNames){
    Args a; a.parse({"a_pr.dat", "--refi", "--se", "x.pdb", "--he"});
    EXPECT_TRUE(a.refine); EXPECT_EQ(a.seedFile, "x.pdb"); EXPECT_EQ(a.vm.count("help"), 1u);
    Args b; EXPECT_THROW(b.parse({"a_pr.dat", "--s", "x"}), po::error);    // --seed or --sym
}

TEST(CommandLineTest, vectorsAccumulateFromPositionalAndRepeatedOptions){
    Args a; a.parse({"--dat", "a_pr.dat", "--dat", "a_sx.dat", "--cemap"});
    EXPECT_EQ(a.datFiles, (std::vector<std::string>{"a_pr.dat", "a_sx.dat"}));
    Args b; b.parse({"a_pr.dat", "--dat", "b_sx.dat"});
    EXPECT_EQ(b.vm["dat"].as<std::vector<std::string> >().size(), 2u);
    Args c; c.parse({"--", "-weird_pr.dat"});                                // after --, everything is positional
    EXPECT_EQ(c.datFiles, std::vector<std::string>{"-weird_pr.dat"});
    Args d; EXPECT_THROW(d.parse({"a.dat", "b.dat"}), po::error);           // one positional (pos.add("dat", 1))
}

TEST(CommandLineTest, valuesAndErrors){
    { Args a; a.parse({"a_pr.dat", "--beta", "-0.1"}); EXPECT_FLOAT_EQ(a.beta, -0.1f); }
    { Args a; a.parse({"a_pr.dat", "--cylinder", "yes"}); EXPECT_TRUE(a.useCylinder); }
    { Args a; a.parse({"a_pr.dat", "--cylinder", "false"}); EXPECT_FALSE(a.useCylinder); }
    { Args a; EXPECT_THROW(a.parse({"a_pr.dat", "--cylinder", "maybe"}), po::error); }
    { Args a; EXPECT_THROW(a.parse({"a_pr.dat", "--alpha", "abc"}), po::error); }
    { Args a; EXPECT_THROW(a.parse({"a_pr.dat", "--ccmultiple", "3.5"}), po::error); }
    { Args a; EXPECT_THROW(a.parse({"a_pr.dat", "--ccmultiple", "-3"}), po::error); }    // Boost: 4294967293
    { Args a; EXPECT_THROW(a.parse({"a_pr.dat", "--sym"}), po::error); }                  // missing value
    { Args a; EXPECT_THROW(a.parse({"a_pr.dat", "--sym", "C1", "--sym", "D2"}), po::error); }
    { Args a; EXPECT_THROW(a.parse({"a_pr.dat", "--unknown"}), po::error); }
    { Args a; EXPECT_THROW(a.parse({"a_pr.dat", "-q"}), po::error); }
    { Args a; EXPECT_THROW(a.parse({"a_pr.dat", "-m", "0.1"}), po::error); }              // -m is mu and neighborContactMin
    { Args a; a.parse({"a_pr.dat", "--mu", "0.2", "--neighborContactMin", "6"}); EXPECT_FLOAT_EQ(a.mu, 0.2f); EXPECT_EQ(a.neighborContactMin, 6u); }
}

TEST(CommandLineTest, helpListsOptionsWithDefaults){
    Args a; std::ostringstream out; out << a.desc; const std::string h = out.str();
    EXPECT_NE(h.find("usage"), std::string::npos);
    EXPECT_NE(h.find("-o [ --sym ] arg (=C1)"), std::string::npos) << h;
    EXPECT_NE(h.find("-f [ --refine ]"), std::string::npos);
    EXPECT_NE(h.find("--mass arg"), std::string::npos);
}
