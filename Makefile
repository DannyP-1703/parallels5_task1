CC = gcc
CFLAGS += -g -Wall
LDFLAGS += -lm

SRCS = src/main.c src/generate.c src/utils.c src/fill.c src/solve.c
HEADERS = src/generate.h src/utils.h src/fill.h src/solve.h

OBJDIR = bin
OBJS = $(patsubst src/%.c,$(OBJDIR)/%.o,$(SRCS))

TARGET = program

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(OBJS) $(HEADERS)
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(LDFLAGS)

$(OBJDIR):
	mkdir -p $(OBJDIR)

$(OBJDIR)/%.o: src/%.c | $(OBJDIR)
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(TARGET) $(OBJS)
	rmdir $(OBJDIR)
