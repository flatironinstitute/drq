c
c  This file contains the options of the drivers, kept in the common
c  blocks /drq_opts_i/ and /drq_opts_r/ until they are set again, and
c  the routines that set and read them.  drq_options sets ifdiff,
c  iwin and cband, drq_diffker_ratio sets rdiff, and
c  drq_diffker_rule sets pdiff; the drivers set ploc and psm from
c  their arguments nqloc and nqsm.  The internal routines read the
c  options through the routines below.
c
c  The options (stored as ifdifopt, iwinopt, cbandopt, iploc, ipsm,
c  ipdif, rdifopt and irefk) and their defaults:
c    - ifdiff = 0: 1 for the difference kernel on quasi-uniform meshes
c        (DMK at the cutoff delta_0, the difference kernel between
c        delta_0 and delta_0/rdiff, and the local part at
c        delta_0/rdiff), 0 without it
c    - iwin = 2: window, 2 for the prolate window, 1 for the Gaussian
c        window (for comparisons only)
c    - cband = 0: bandlimit c of the prolate window; 0 selects c from
c        eps
c    - ploc = 0: node order of the rule for the local part; 0 selects
c        min(21,norder+7)
c    - psm = 0: node order of the rule for the sources of DMK; 0, or
c        any value up to norder+1, selects the surface nodes
c    - pdiff = 0: node order of the rule for the difference kernel; 0
c        means none set, and ifdiff = 1 then gives ier = 34
c    - rdiff = 2: ratio of the two cutoffs of the difference kernel
c    - irefk = 0: 1 evaluates the kernels of the local part and the
c        difference kernel by plain Fortran loops instead of the SIMD
c        kernels (for testing the SIMD kernels)
c
c  Routines in this file:
c    - drq_set_opts: sets ifdiff, iwin and cband
c    - drq_set_ploc, drq_get_ploc: set and get ploc
c    - drq_set_psm, drq_get_psm: set and get psm
c    - drq_set_pdiff, drq_get_pdiff: set and get pdiff
c    - drq_set_refker, drq_get_refker: set and get irefk
c    - drq_get_ifdiff: gets ifdiff
c    - drq_get_window: gets iwin
c    - drq_set_ratio, drq_get_ratio: set and get rdiff
c    - drq_get_cband: gets cband
c    - drq_opts_data (block data): the defaults
c
      subroutine drq_set_opts(ifdiff,iwin,cband)
c
c  Sets ifdiff, iwin and cband (drq_options): a nonzero ifdiff is
c  taken as 1, iwin other than 1 as 2, and a negative cband as 0.
c
      implicit none
      integer *8 ifdiff,iwin
      real *8 cband
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      real *8 cbandopt,rdifopt
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_r/ cbandopt,rdifopt
      ifdifopt = 0
      if (ifdiff.ne.0) ifdifopt = 1
      iwinopt = 2
      if (iwin.eq.1) iwinopt = 1
      cbandopt = max(0.0d0,cband)
      return
      end
c
c
c
      subroutine drq_set_ploc(ploc)
c
c  Sets ploc, the node order of the rule for the local part; a negative
c  ploc is taken as 0.
c
      implicit none
      integer *8 ploc
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      iploc = max(0_8,ploc)
      return
      end
c
c
c
      subroutine drq_get_ploc(ploc)
c
c  Returns ploc, the node order of the rule for the local part.
c
      implicit none
      integer *8 ploc
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      ploc = iploc
      return
      end
c
c
c
      subroutine drq_set_psm(psm)
c
c  Sets psm, the node order of the rule for the sources of DMK; a
c  negative psm is taken as 0.
c
      implicit none
      integer *8 psm
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      ipsm = max(0_8,psm)
      return
      end
c
c
c
      subroutine drq_get_psm(psm)
c
c  Returns psm, the node order of the rule for the sources of DMK.
c
      implicit none
      integer *8 psm
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      psm = ipsm
      return
      end
c
c
c
      subroutine drq_set_pdiff(pdiff)
c
c  Sets pdiff, the node order of the rule for the difference kernel
c  (drq_diffker_rule); a negative pdiff is taken as 0.
c
      implicit none
      integer *8 pdiff
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      ipdif = max(0_8,pdiff)
      return
      end
c
c
c
      subroutine drq_get_pdiff(pdiff)
c
c  Returns pdiff, the node order of the rule for the difference kernel.
c
      implicit none
      integer *8 pdiff
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      pdiff = ipdif
      return
      end
c
c
c
      subroutine drq_set_refker(iref)
c
c  Sets irefk: 1 if iref is nonzero (the plain Fortran kernels), 0
c  otherwise (the SIMD kernels).
c
      implicit none
      integer *8 iref
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      irefk = 0
      if (iref.ne.0) irefk = 1
      return
      end
c
c
c
      subroutine drq_get_refker(iref)
c
c  Returns irefk in iref: 1 for the plain Fortran kernels, 0 for the
c  SIMD kernels.
c
      implicit none
      integer *8 iref
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      iref = irefk
      return
      end
c
c
c
      subroutine drq_get_ifdiff(ifdiff)
c
c  Returns ifdiff: 1 for the difference kernel, 0 without it.
c
      implicit none
      integer *8 ifdiff
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      ifdiff = ifdifopt
      return
      end
c
c
c
      subroutine drq_get_window(iwin)
c
c  Returns the window iwin: 2 for the prolate window, 1 for the
c  Gaussian window.
c
      implicit none
      integer *8 iwin
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      iwin = iwinopt
      return
      end
c
c
c
      subroutine drq_set_ratio(rdiff)
c
c  Sets rdiff, the ratio of the two cutoffs of the difference kernel
c  (drq_diffker_ratio).
c
      implicit none
      real *8 rdiff
      real *8 cbandopt,rdifopt
      common /drq_opts_r/ cbandopt,rdifopt
      rdifopt = rdiff
      return
      end
c
c
c
      subroutine drq_get_ratio(rdiff)
c
c  Returns rdiff, the ratio of the two cutoffs of the difference kernel.
c
      implicit none
      real *8 rdiff
      real *8 cbandopt,rdifopt
      common /drq_opts_r/ cbandopt,rdifopt
      rdiff = rdifopt
      return
      end
c
c
c
      subroutine drq_get_cband(cband)
c
c  Returns cband, the bandlimit of the prolate window (0: chosen from
c  eps).
c
      implicit none
      real *8 cband
      real *8 cbandopt,rdifopt
      common /drq_opts_r/ cbandopt,rdifopt
      cband = cbandopt
      return
      end
c
c
c
      block data drq_opts_data
c
c  The defaults of the options.
c
      implicit none
      integer *8 ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      real *8 cbandopt,rdifopt
      common /drq_opts_i/ ifdifopt,iwinopt,iploc,irefk,ipsm,ipdif
      common /drq_opts_r/ cbandopt,rdifopt
      data ifdifopt /0/, iwinopt /2/, iploc /0/, irefk /0/, ipsm /0/
      data ipdif /0/
      data cbandopt /0.0d0/, rdifopt /2.0d0/
      end
