CXX ?= clang++
CXXFLAGS ?= -O3 -std=c++20 -Wall -Wextra -pedantic
LDFLAGS ?=

SRC := src/refract.cpp
BIN := refract

.PHONY: all clean test

all: $(BIN)

$(BIN): $(SRC)
	$(CXX) $(CXXFLAGS) $(SRC) -o $(BIN) $(LDFLAGS)

test: $(BIN)
	python3 -m unittest discover -s tests -p 'test_*.py'

clean:
	rm -f $(BIN)
