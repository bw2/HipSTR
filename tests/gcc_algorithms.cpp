// Prints the values that the tests in src/gcc_algorithms.rs expect. Compile it with GCC and run it with "sort" or "heap":
//   g++ -O2 -std=c++11 tests/gcc_algorithms.cpp -o /tmp/gcc_algorithms
//   /tmp/gcc_algorithms sort > tests/gcc_sort_hashes.in && /tmp/gcc_algorithms heap > tests/gcc_heap_hashes.in
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <utility>
#include <vector>

typedef std::pair<uint64_t, uint64_t> Item;

static bool less(const Item& a, const Item& b){ return a.first < b.first; }

static std::vector<Item> items(uint64_t n, uint64_t num_keys, uint64_t state){
  std::vector<Item> result;
  for (uint64_t i = 0; i < n; i++){
    state = state*6364136223846793005ULL + 1442695040888963407ULL;
    result.push_back(Item((state >> 33) % num_keys, i));
  }
  return result;
}

static std::vector<Item> organ_pipe(uint64_t n){
  std::vector<Item> result;
  for (uint64_t i = 0; i < n; i++)
    result.push_back(Item((i % 2 == 0 ? i/2 : n/2 + i/2)/3, i));
  return result;
}

static void print_order_hash(const std::vector<Item>& items){
  uint64_t hash = 14695981039346656037ULL;
  for (size_t i = 0; i < items.size(); i++)
    hash = (hash ^ items[i].second)*1099511628211ULL;
  printf("    %llu,\n", (unsigned long long)hash);
}

int main(int argc, char** argv){
  printf("[\n");
  if (argc > 1 && strcmp(argv[1], "sort") == 0){
    uint64_t sizes[][2] = {{5, 2}, {16, 3}, {17, 3}, {40, 4}, {100, 7}, {1000, 10}, {5000, 40}};
    for (int i = 0; i < 7; i++){
      std::vector<Item> sorted = items(sizes[i][0], sizes[i][1], 1+i);
      std::sort(sorted.begin(), sorted.end(), less);
      print_order_hash(sorted);
    }
    std::vector<Item> sorted = organ_pipe(4096);
    std::sort(sorted.begin(), sorted.end(), less);
    print_order_hash(sorted);
  }
  else {
    uint64_t sizes[][2] = {{3, 2}, {10, 3}, {64, 5}, {501, 9}};
    for (int i = 0; i < 4; i++){
      std::vector<Item> heap = items(sizes[i][0], sizes[i][1], 100+i), extra = items(sizes[i][0], sizes[i][1], 200+i), popped;
      std::make_heap(heap.begin(), heap.end(), less);
      for (size_t j = 0; j < extra.size(); j++){
        heap.push_back(Item(extra[j].first, sizes[i][0]+extra[j].second));
        std::push_heap(heap.begin(), heap.end(), less);
        std::pop_heap(heap.begin(), heap.end(), less);
        popped.push_back(heap.back());
        heap.pop_back();
      }
      while (!heap.empty()){
        std::pop_heap(heap.begin(), heap.end(), less);
        popped.push_back(heap.back());
        heap.pop_back();
      }
      print_order_hash(popped);
    }
  }
  printf("]\n");
  return 0;
}
