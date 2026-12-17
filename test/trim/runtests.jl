# Build test/trim/app.jl with `juliac --trim=safe` and run it:
#   julia --project=test/trim test/trim/runtests.jl
# (the project has AppleAccelerate dev'ed from the repository, and JuliaC). Trimming a
# program that loads AppleAccelerate needs Julia 1.13.
using Test

@testset "juliac --trim" begin
    if VERSION < v"1.13"
        @info "skipped: trimming a program that loads AppleAccelerate needs Julia 1.13"
    else
        here = @__DIR__
        mktempdir() do dir
            build = joinpath(dir, "build")
            juliac = `$(Base.julia_cmd()) --startup-file=no --project=$here -m JuliaC
                      --output-exe app --bundle $build --trim=safe --experimental
                      --project $here $(joinpath(here, "app.jl"))`
            @test success(pipeline(juliac; stdout, stderr))
            app = joinpath(build, "bin", "app")
            @test isfile(app)
            isfile(app) && @test readchomp(`$app`) == "ok"
        end
    end
end
