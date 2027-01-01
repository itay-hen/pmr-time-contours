all: upmr/general/upmr contour/contour
upmr/general/upmr:
	$(MAKE) -C upmr/general
contour/contour:
	$(MAKE) -C contour
test: all
	cd upmr/general && sh flip/check.sh && python3 flip/grid.py
	$(MAKE) -C contour test
	cd checks && python3 check_contour.py
figures:
	cd fig2_linear && python3 analyze.py
	cd fig3_fig4_multipoint && python3 analyze.py > results.txt && python3 derive.py > derived.txt && python3 plot.py
	cd fig5_average_phase && python3 analyze.py && python3 plot.py
	cd fig6_real_time && python3 analyze.py
clean:
	$(MAKE) -C upmr/general clean
	$(MAKE) -C contour clean
.PHONY: all test figures clean
