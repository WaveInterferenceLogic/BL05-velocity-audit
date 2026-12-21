CXX ?= g++
PYTHON ?= python3
CXXFLAGS := -O3 -std=c++17 -Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Werror -fno-fast-math -ffp-contract=off
LDFLAGS := -lm

all: bl05_velocity_audit

bl05_velocity_audit: bl05_velocity_audit.cpp
	$(CXX) $(CXXFLAGS) bl05_velocity_audit.cpp -o bl05_velocity_audit $(LDFLAGS)

summary: bl05_velocity_audit
	./bl05_velocity_audit --config bl05_audit_config.ini

check: bl05_velocity_audit
	./bl05_velocity_audit --config bl05_audit_config.ini --verify-golden golden_bl05_fixture.json
	$(PYTHON) verify_bl05_v3_golden.py --config bl05_audit_config.ini --verify-golden golden_bl05_fixture.json

mc: bl05_velocity_audit
	./bl05_velocity_audit --config bl05_audit_config.ini --verify-golden golden_bl05_fixture.json --run-mc 10000
	$(PYTHON) verify_bl05_v3_golden.py --config bl05_audit_config.ini --verify-golden golden_bl05_fixture.json --run-mc 10000

audit:
	bash ./run_parity.sh --mc

clean:
	rm -f bl05_velocity_audit bl05_velocity_audit.exe

.PHONY: all summary check mc audit clean
