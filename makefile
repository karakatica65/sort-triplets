CXX = g++
CXXFLAGS = -O3 -march=native -std=c++17 -fopenmp -Wall -Wextra -pipe
LDFLAGS = -fopenmp

SRC = src/main.cpp src/sort_algorithms.cpp
BIN = sort_triplets

TEST_SRC = tests/test.cpp
TEST_BIN = test_runner

.PHONY: all build test

all: build test

build: $(BIN)

$(BIN): $(SRC)
	$(CXX) $(CXXFLAGS) $(SRC) -o $(BIN) $(LDFLAGS)

test: $(TEST_BIN)

$(TEST_BIN): $(TEST_SRC)
	$(CXX) $(CXXFLAGS) $(TEST_SRC) src/sort_algorithms.cpp -o $(TEST_BIN) $(LDFLAGS)
