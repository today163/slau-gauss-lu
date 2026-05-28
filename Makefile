program: main.o matrix_utils.o gauss.o lu.o experiments.o
	g++ main.o matrix_utils.o gauss.o lu.o experiments.o -o program

main.o: main.cpp experiments.hpp
	g++ -std=c++17 -stdlib=libc++ main.cpp -c

matrix_utils.o: matrix_utils.cpp matrix_utils.hpp
	g++ -std=c++17 -stdlib=libc++ matrix_utils.cpp -c

gauss.o: gauss.cpp gauss.hpp matrix_utils.hpp
	g++ -std=c++17 -stdlib=libc++ gauss.cpp -c

lu.o: lu.cpp lu.hpp
	g++ -std=c++17 -stdlib=libc++ lu.cpp -c

experiments.o: experiments.cpp experiments.hpp matrix_utils.hpp gauss.hpp lu.hpp
	g++ -std=c++17 -stdlib=libc++ experiments.cpp -c

clean:
	rm -f program *.o

run:
	./program
