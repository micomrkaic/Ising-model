# Makefile — 2D Ising Model Simulator

CC     := gcc
TARGET := ising
SRC    := ising.c

UNAME := $(shell uname -s)

ifeq ($(UNAME), Darwin)
    BREW_PREFIX := $(shell brew --prefix 2>/dev/null || echo /usr/local)
    PKG_CONFIG  := PKG_CONFIG_PATH=$(BREW_PREFIX)/lib/pkgconfig pkg-config
else
    PKG_CONFIG  := pkg-config
endif

CFLAGS  := -O3 -std=c17 -Wall -Wextra -Wpedantic \
           -Wno-unused-parameter \
           $(shell $(PKG_CONFIG) --cflags sdl2 SDL2_ttf)

LDFLAGS := $(shell $(PKG_CONFIG) --libs sdl2 SDL2_ttf) -lm

ifeq ($(UNAME), Darwin)
    LDFLAGS += -framework Cocoa
endif

.PHONY: all clean run info

all: $(TARGET)

$(TARGET): $(SRC)
	$(CC) $(CFLAGS) $< -o $@ $(LDFLAGS)

run: $(TARGET)
	./$(TARGET)

clean:
	$(RM) $(TARGET)

info:
	@echo "Platform : $(UNAME)"
	@echo "CFLAGS   : $(CFLAGS)"
	@echo "LDFLAGS  : $(LDFLAGS)"
