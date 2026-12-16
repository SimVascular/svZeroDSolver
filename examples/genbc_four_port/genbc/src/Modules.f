c     Created by Mahdi Esmaily Moghadam 05-25-2011

      MODULE COM

      LOGICAL pCorr, qCorr

      INTEGER nUnknowns, nDirichletSrfs, nNeumannSrfs, nXprint

      REAL(KIND=8) pConv, qConv

      INTEGER, ALLOCATABLE :: srfToXPtr(:), srfToXdPtr(:)

      REAL(KIND=8), ALLOCATABLE :: QNeumann(:,:), PDirichlet(:,:),
     2   offset(:), Xprint(:)

      END MODULE COM
