#include <gtest/gtest.h>
#include <algorithm>
#include <complex>
#include <iterator>
#include <list>
#include <map>
#include <optional>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std::string_literals;
#include <fstream>
#include <cstdio>
#include <exception>
#include <misc.hpp>
#include "compare.hpp"

using namespace NRG;

TEST(misc, containers) {
  {
    std::list l = {1, 2, 3, 4};
    auto b = get_back(l);
    EXPECT_EQ(b, 4);
    auto f = get_front(l);
    EXPECT_EQ(f, 1);
  }
}

TEST(misc, strings) {
  {
    auto str = "123  "s;
    auto res = strip_trailing_whitespace(str);
    EXPECT_EQ(res, "123"s);
  }
}

TEST(misc, tokenizer) {
  {
    auto str = "1 2 3 4"s;
    string_token st(str);
    EXPECT_EQ(st.find("1"), true);
    EXPECT_EQ(st.find("2"), true);
    EXPECT_EQ(st.find("3"), true);
    EXPECT_EQ(st.find("4"), true);
    EXPECT_EQ(st.find("5"), false);
  }
  {
    auto str = "ab cd ef";
    string_token st(str);
    EXPECT_EQ(st.find("ab"), true);
    EXPECT_EQ(st.find("cd"), true);
    EXPECT_EQ(st.find("ef"), true);
    EXPECT_EQ(st.not_found(), std::vector<std::string>{});
    EXPECT_EQ(st.find("gh"), false);
    EXPECT_EQ(st.not_found(), std::vector<std::string>{});
  }
  {
    string_token st("c a b a");
    EXPECT_EQ(st.not_found(), (std::vector<std::string>{"a", "b", "c"}));
    EXPECT_EQ(st.find("b"), true);
    EXPECT_EQ(st.not_found(), (std::vector<std::string>{"a", "c"}));
  }
}

TEST(misc, get_back) { 
  std::list a = {31,44,55,66,71,82};
  const auto b = get_back(a);   
  EXPECT_EQ(std::size(a), 5); 
  EXPECT_EQ(b, 82);          
  EXPECT_EQ(a.back(), 71);
  EXPECT_EQ(a.front(), 31);

	std::list<int> empty_list;
 	EXPECT_THROW(get_back(empty_list), std::runtime_error);

}

TEST(misc, get_front) {
  std::list a = {31,44,55,66,71,82};
  const auto b = get_front(a);
  EXPECT_EQ(std::size(a), 5);
  EXPECT_EQ(b, 31);
  EXPECT_EQ(a.back(), 82);
  EXPECT_EQ(a.front(), 44);
}

TEST(misc, switch3) {
	EXPECT_EQ(switch3(2,3,10,4,15,2,88),88);
  EXPECT_EQ(switch3(3,3,10,4,15,2,88),10);
  EXPECT_EQ(switch3(4,3,10,4,15,2,88),15);
  EXPECT_THROW(switch3(1,3,10,4,15,2,88), std::runtime_error);
}

TEST(misc, nextline) {
	auto file = safe_open_for_reading("txt/nextline.txt");
  const std::vector<std::string> result = {"zdravo", "nekaj", "adijo"};
	for(int i = 0; i < 3; i++){
		EXPECT_EQ(nextline(file),result[i]);
	}
	EXPECT_EQ(nextline(file), std::nullopt);	

	auto empty_file = safe_open_for_reading("txt/empty.txt");
	EXPECT_EQ(nextline(empty_file), std::nullopt);

	std::istringstream indented_comments("   # komentar\n\t\nvalue\n");
	EXPECT_EQ(nextline(indented_comments), "value"s);
}

TEST(misc, strip_trailing_whitespace) {
	const auto a = " test  \t \n  ";
	EXPECT_EQ(strip_trailing_whitespace(a), " test");

	EXPECT_EQ(strip_trailing_whitespace("  \t   \n  "s), ""s);

	const std::string high_bit = "test"s + static_cast<char>(0x80);
	EXPECT_EQ(strip_trailing_whitespace(high_bit), high_bit);
}



TEST(misc, block) {
	const auto nekaj = parser("txt/block.txt", "nekaj");
  const auto nekaj_drugega = parser("txt/block.txt", "nekaj drugega");
  const auto nekaj_tretjega = parser("txt/block.txt", "nekaj tretjega");
	
  const std::map nekaj_map = {std::pair("a"s, "2"s), std::pair("b"s, "3"s), std::pair("c"s, "4"s)};
  const std::map nekaj_drugega_map = {std::pair("d"s, "5"s), std::pair("c"s, "6"s), std::pair("e"s, "10"s)};
  const std::map nekaj_tretjega_map = {std::pair("abs"s, "79"s)};

	compare(nekaj, nekaj_map);
  compare(nekaj_drugega, nekaj_drugega_map);
  compare(nekaj_tretjega, nekaj_tretjega_map);
	EXPECT_THROW(parser("txt/block.txt", "zadeva"), std::runtime_error); 
}

TEST(misc, block_whitespace) {
	const auto filename = "txt/block_whitespace.txt";
	{
		std::ofstream file(filename);
		file << "   # comment before block\n"
		     << "   [param]\n"
		     << "  alpha = 1\n"
		     << "beta= yes  \n"
		     << "   [extra]\n"
		     << " gamma = 2\n";
	}

	const auto parsed = parser(filename, "param");
	const std::map expected = {std::pair("alpha"s, "1"s), std::pair("beta"s, "yes"s)};
	compare(parsed, expected);
	EXPECT_THROW(parser(filename, "missing"), std::runtime_error);

	std::remove(filename);
}

TEST(misc, block_duplicate_trimmed_keys_throw) {
	const auto filename = "txt/block_duplicate.txt";
	{
		std::ofstream file(filename);
		file << "[param]\n"
		     << "alpha=1\n"
		     << " alpha = 2\n";
	}

	EXPECT_THROW(parser(filename, "param"), std::runtime_error);
	std::remove(filename);
}

TEST(misc, skip_comments){
  auto file = safe_open_for_reading("txt/nextline.txt");
  const std::vector result = {"zdravo"s, "nekaj"s, "adijo"s};
	std::string line;
  for(int i = 0; i < 3; i++){
		skip_comments(file);
		std::getline(file,line);
    EXPECT_EQ(line,result[i]);
  }
  skip_comments(file);
  std::getline(file,line);
  EXPECT_EQ(nextline(file),std::nullopt);
}

TEST(misc, sortfirst){
	std::vector a = {std::pair(12,5), std::pair(12,4), std::pair(99, 122), std::pair(-10, 41), std::pair(42, 21)};
  std::sort(a.begin(), a.end(), sortfirst());
	const std::vector mpkey = {-10, 12, 12, 42, 99};
	const std::vector mpval = {41,  5,  4,  21, 122};
	auto i = 0;
	for (const auto& [key, val]: a) {
		EXPECT_EQ(mpkey[i], key);
		EXPECT_EQ(mpval[i], val);
		i++;
	}
}

TEST(misc, vector_of_keys){
	const std::map a = {std::pair(12,5), std::pair(99, 122), std::pair(-10, 41), std::pair(42, 21)};
	const auto b = vector_of_keys(a);
	const std::vector expected = {-10,12,42,99};
  ASSERT_EQ(b, expected);
}

TEST(misc, complex_data_detects_header_marker) {
	const auto filename = "complex_data_header.txt";
	{
		std::ofstream file(filename);
		file << "#! 9\n"
		     << "# symtype U1\n"
		     << "   # extra header\n"
		     << "# COMPLEX\n"
		     << "0 1\n";
	}

	EXPECT_TRUE(complex_data(filename));
	std::remove(filename);
}

TEST(misc, complex_data_stops_at_payload) {
	const auto filename = "complex_data_payload.txt";
	{
		std::ofstream file(filename);
		file << "#! 9\n"
		     << "# symtype U1\n"
		     << "0 COMPLEX\n"
		     << "# COMPLEX\n";
	}

	EXPECT_FALSE(complex_data(filename));
	std::remove(filename);
}
