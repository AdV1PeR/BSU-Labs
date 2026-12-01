CC = clang
CXX = clang++
CFLAGS = -std=c11 -O2 -Wall -Wextra -Werror
CXXFLAGS = -std=c++17 -O2 -Wall -Wextra -Werror
ROOT := $(shell pwd)
OUTDIR := $(ROOT)/bin

.PHONY: all clean run menu test test-lab1 test-lab2 test-lab3 test-lab4 test-lab5 test-lab6 test-lab7 lab1 lab2 lab3 lab4 lab5 lab6 lab7

all: lab1 lab2 lab3 lab4 lab5 lab6 lab7

$(OUTDIR):
	mkdir -p '$(OUTDIR)'

lab1: | $(OUTDIR)
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб1" "$(ROOT)/лаб1/main.c" "$(ROOT)/лаб1/cipher.c" -o "$(OUTDIR)/lab1"

test-lab1: | $(OUTDIR)
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб1" "$(ROOT)/лаб1/test_cipher.c" "$(ROOT)/лаб1/cipher.c" -o "$(OUTDIR)/test_lab1"
	"$(OUTDIR)/test_lab1"

lab2: | $(OUTDIR)
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб2" "$(ROOT)/лаб2/main.c" "$(ROOT)/лаб2/bigmath.c" -o "$(OUTDIR)/lab2"

test-lab2: | $(OUTDIR)
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб2" "$(ROOT)/лаб2/test_bigmath.c" "$(ROOT)/лаб2/bigmath.c" -o "$(OUTDIR)/test_lab2"
	"$(OUTDIR)/test_lab2"

test-lab3: lab3
	"$(OUTDIR)/lab3"

test-lab4: | $(OUTDIR)
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб4" "$(ROOT)/лаб4/test_sha256.c" "$(ROOT)/лаб4/sha256.c" -o "$(OUTDIR)/test_lab4"
	"$(OUTDIR)/test_lab4"

lab3: | $(OUTDIR)
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб3" "$(ROOT)/лаб3/main.c" "$(ROOT)/лаб3/belt.c" -o "$(OUTDIR)/lab3"

lab4: | $(OUTDIR)
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб4" "$(ROOT)/лаб4/main.c" "$(ROOT)/лаб4/sha256.c" -o "$(OUTDIR)/lab4"

lab5: | $(OUTDIR)
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб5" -I"$(ROOT)/лаб2" "$(ROOT)/лаб5/main.c" "$(ROOT)/лаб5/rsa.c" "$(ROOT)/лаб2/bigmath.c" -o "$(OUTDIR)/lab5"

lab6: | $(OUTDIR)
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб6" -I"$(ROOT)/лаб3" -I"$(ROOT)/лаб4" -I"$(ROOT)/лаб2" "$(ROOT)/лаб6/main.c" "$(ROOT)/лаб6/dh.c" "$(ROOT)/лаб3/belt.c" "$(ROOT)/лаб4/sha256.c" "$(ROOT)/лаб2/bigmath.c" -o "$(OUTDIR)/lab6"

lab7: | $(OUTDIR)
	@mkdir -p "$(ROOT)/build/lab7obj"
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб3" -c "$(ROOT)/лаб3/belt.c" -o "$(ROOT)/build/lab7obj/belt.o"
	$(CC) $(CFLAGS) -I"$(ROOT)/лаб7" -I"$(ROOT)/лаб3" -c "$(ROOT)/лаб7/belt_hash.c" -o "$(ROOT)/build/lab7obj/belt_hash.o"
	$(CXX) $(CXXFLAGS) -I"$(ROOT)/лаб7" -I"$(ROOT)/лаб3" "$(ROOT)/лаб7/main.cpp" "$(ROOT)/лаб7/bign.cpp" "$(ROOT)/build/lab7obj/belt.o" "$(ROOT)/build/lab7obj/belt_hash.o" -o "$(OUTDIR)/lab7"

test-lab5: lab5
	"$(OUTDIR)/lab5"

test-lab6: lab6
	"$(OUTDIR)/lab6"

test-lab7: lab7
	"$(OUTDIR)/lab7"

test: test-lab1 test-lab2 test-lab3 test-lab4 test-lab5 test-lab6 test-lab7

run:
	./run_labs.sh --all

menu:
	./run_labs.sh

clean:
	rm -rf '$(OUTDIR)'
