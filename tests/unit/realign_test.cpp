#include <fstream>
#include <string>

#include "catch2/catch.hpp"

#include "panisoguard/pangenome.hpp"
#include "panisoguard/realign.hpp"
#include "test_util.hpp"

using namespace panisoguard;

namespace {
std::string write(const std::string& name, const std::string& text) {
  const std::string p = scratch("panisoguard_realign_" + name);
  std::ofstream(p) << text;
  return p;
}
}  // namespace

TEST_CASE("crc32 is the zlib one", "[realign]") {
  REQUIRE(crc32("123456789") == 0xCBF43926u);
  REQUIRE(crc32("") == 0u);
}

TEST_CASE("intervals are lifted through an assembly alignment", "[realign]") {
  // plus strand: 30000 bases equal, 100 absent from the contig, 30000 equal, 50 only in the contig, 1000 equal
  const std::string fwd = "c1\t70000\t0\t61050\t+\tchr1\t900000\t100000\t161100\t61000\t61150\t60\ttp:A:P\tcg:Z:30000M100D30000M50I1000M\n";
  // minus strand: the contig's first base is the reference's last
  const std::string rev = "c2\t60000\t0\t60000\t-\tchr2\t900000\t200000\t260000\t60000\t60000\t60\ttp:A:P\tcg:Z:60000M\n";
  // none of these may be used: low MAPQ, short, secondary
  const std::string bad = "c3\t60000\t0\t60000\t+\tchr3\t900000\t0\t60000\t60000\t60000\t4\ttp:A:P\tcg:Z:60000M\n"
                          "c3\t60000\t0\t40000\t+\tchr3\t900000\t0\t40000\t40000\t40000\t60\ttp:A:P\tcg:Z:40000M\n"
                          "c3\t60000\t0\t60000\t+\tchr3\t900000\t0\t60000\t60000\t60000\t60\ttp:A:S\tcg:Z:60000M\n";
  const auto l = lift_to_reference(write("a.paf", fwd + rev + bad),
      {{"c1", 1000, 2000}, {"c1", 29990, 30010}, {"c1", 40000, 40100}, {"c1", 60010, 60020}, {"c1", 61000, 61100},
       {"c2", 100, 300}, {"c3", 100, 300}, {"c4", 100, 300}});
  auto is = [&](std::size_t i, const char* c, int64_t s, int64_t e, bool full) {
    CAPTURE(i, l[i].chrom, l[i].start, l[i].end, l[i].full);
    CHECK((l[i].chrom == c && l[i].start == s && l[i].end == e && l[i].full == full));
  };
  is(0, "chr1", 101000, 102000, true);
  is(1, "chr1", 129990, 130110, true);     // across the deletion: 120 bases of the reference
  is(2, "chr1", 140100, 140200, true);
  is(3, "chr1", 160100, 160101, true);     // inside the insertion: one place of the reference
  is(4, "chr1", 161050, 161100, false);    // its end lies beyond the alignment
  is(5, "chr2", 259700, 259900, true);
  CHECK(l[6].chrom.empty());
  CHECK(l[7].chrom.empty());
}

TEST_CASE("a PAF without base alignment is refused", "[realign]") {
  const std::string p = write("b.paf", "c1\t60000\t0\t60000\t+\tchr1\t900000\t0\t60000\t60000\t60000\t60\ttp:A:P\n");
  REQUIRE_THROWS_WITH(lift_to_reference(p, {{"c1", 1, 2}}), Catch::Contains("no cg tag"));
}

TEST_CASE("the deletion table matches by length and place", "[realign]") {
  const DeletionTable d(write("del.tsv", "chrom\tpos\tlength\tpeople\thaplotypes\nchr1\t1000\t300\t5\t7\nchr1\t1200\t303\t9\t10\nchr1\t9000\t20\t3\t3\n"));
  REQUIRE(d.size() == 3);
  CHECK(d.match("chr1", {1000, 1300}) == std::make_pair(9, 10));   // both within 6 bp of length and 300 of place: the commoner
  CHECK(d.match("chr1", {1000, 1295}) == std::make_pair(5, 7));    // 303 is more than 5.9 off
  CHECK(d.match("chr1", {1600, 1900}) == std::make_pair(0, 0));
  CHECK(d.match("chr1", {9020, 9042}) == std::make_pair(3, 3));    // 2 bp of slop, 22 of place
  CHECK(d.match("chr1", {9023, 9045}) == std::make_pair(0, 0));
  CHECK(d.match("chr2", {1000, 1300}) == std::make_pair(0, 0));
}

TEST_CASE("what most of the reads say on a haplotype", "[realign]") {
  HaplotypeReads r;
  r.same_canonical = 3; r.unspliced = 2;
  CHECK(std::string(r.kind(false)) == "created");
  CHECK(std::string(r.kind(true)) == "mixed");
  r.unspliced = 4;
  CHECK(std::string(r.kind(true)) == "unspliced");
  r.shifted_known = 9;
  CHECK(std::string(r.kind(true)) == "shifted");
}

TEST_CASE("the panel names files beside itself and is checked", "[realign]") {
  const std::string h = write("h.fa", ">c\nA\n");
  const auto p = read_panel(write("panel.tsv", "name\tpopulation\tfasta\tpaf\nA_mat\tEUR\t" + h.substr(h.rfind('/') + 1) + "\t" + h + "\n"));
  REQUIRE(p.size() == 1);
  CHECK(p[0].fasta == h);
  CHECK(p[0].population == "EUR");
  REQUIRE_THROWS_WITH(read_panel(write("panel2.tsv", "name\tpopulation\tfasta\nx\ty\tz\n")), Catch::Contains("no column 'paf'"));
  REQUIRE_THROWS_WITH(read_panel(write("panel3.tsv", "name\tpopulation\tfasta\tpaf\nx\ty\tnot_there.fa\tz\n")), Catch::Contains("cannot read"));
}

TEST_CASE("the kind column of a junction file", "[realign]") {
  const auto t = read_pangenome_junctions(write("j.tsv",
      "chr1\t101\t200\t+\t3\ta,b\tunspliced\nchr1\t101\t200\t+\t1\tc\tcreated\nchr1\t301\t400\t+\t3\nchr1\t301\t400\t+\t3\t.\tdeletion\n"));
  CHECK(t.find_exact("chr1", Strand::kPlus, {100, 200})->kind == "created");
  CHECK(t.find_exact("chr1", Strand::kPlus, {300, 400})->kind == "deletion");
}
