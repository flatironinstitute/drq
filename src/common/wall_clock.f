c
c  This file contains the wall clock used for all timings of the
c  package.
c
c  Routines in this file:
c    - drq_wtime: wall-clock time in seconds (omp_get_wtime)
c
      real *8 function drq_wtime()
c
c  Returns the wall-clock time in seconds, omp_get_wtime().
c
      implicit none
      real *8 omp_get_wtime
      external omp_get_wtime

      drq_wtime = omp_get_wtime()

      return
      end
