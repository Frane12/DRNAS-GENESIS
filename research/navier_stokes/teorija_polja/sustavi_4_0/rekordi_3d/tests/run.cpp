#include "../jni/records.hpp"
#include <iostream>
using namespace drnas;
int main(int argc, char **argv) {
  if (argc != 7)
    return 2;
  Episode e(argv[1], atoi(argv[2]), atoi(argv[3]), atof(argv[4]), atoi(argv[5]),
            atof(argv[6]), 3);
  while (!e.done())
    e.step();
  e.finish();
  std::cout << e.samples.size() << " samples, " << e.records
            << " doublings, peak " << e.top / e.initial << ", outer ratio "
            << e.worstTail << std::endl;
}
