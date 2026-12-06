CC      = gcc
CFLAGS  = -O3 -std=c11 -Wall -Wextra -Werror -pedantic
LDFLAGS = -lm

SRC_DIR   = src
BUILD_DIR = build
TARGET    = $(BUILD_DIR)/solver_fba

SRCS = $(SRC_DIR)/main.c $(SRC_DIR)/fba_matrix.c $(SRC_DIR)/simplex.c
OBJS = $(BUILD_DIR)/main.o $(BUILD_DIR)/fba_matrix.o $(BUILD_DIR)/simplex.o
HDRS = $(SRC_DIR)/fba_matrix.h $(SRC_DIR)/simplex.h

.PHONY: all clean run memcheck

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $(TARGET) $(OBJS) $(LDFLAGS)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c $(HDRS)
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

run: $(TARGET)
	@mkdir -p results/benchmarks
	./$(TARGET)

memcheck: $(TARGET)
	valgrind --leak-check=full --show-leak-kinds=all --error-exitcode=1 ./$(TARGET) --memcheck

clean:
	rm -rf $(BUILD_DIR)/*.o $(TARGET)
