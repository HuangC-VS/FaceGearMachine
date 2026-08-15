    module HC_NewAddedParam
        implicit none

        ! 新增参数结构体：用于承载后续新增的齿面偏置参数。
        ! 本模块不依赖任何现有模块，可作为动态库的独立接口类型。
        type::HC_NewParam_Tan
            ! 绕 x 轴偏置角 lambda。
            ! 约定：字段按 degree 语义传入，使用处需乘以 degree 常量转换为弧度。
            real::lambda=0d0
        end type HC_NewParam_Tan

    end module HC_NewAddedParam
