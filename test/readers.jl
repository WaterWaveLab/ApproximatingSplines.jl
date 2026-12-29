# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module ReaderTests
using ApproximatingSplines, Aqua, Documenter, ExplicitImports, Test

@testset "Julia help and pasted examples" begin
    for name in names(ApproximatingSplines)
        text = string(Base.Docs.doc(Base.Docs.Binding(ApproximatingSplines,name)))
        @test !occursin("No documentation found",text)
        @test occursin("jldoctest",text)
        @test occursin(string(name),text)
    end
    mktempdir() do root
        mkdir(joinpath(root,"src"))
        Documenter.makedocs(;root,format=Documenter.HTML(edit_link=nothing,disable_git=true),
            sitename="ApproximatingSplines",remotes=nothing,doctest=:only,
            modules=[ApproximatingSplines])
    end
    for page in ("README.md","AGENTS.md","VALIDATION.md","llms.txt","docs/agent/SKILL.md")
        doc = read(joinpath(pkgdir(ApproximatingSplines),page),String)
        examples = [ex[1] for ex in eachmatch(r"```julia\n(.*?)```"s,doc) if !occursin("Pkg.",ex[1])]
        @test !isempty(examples)
        session = Module()
        for ex in examples
            @test (include_string(session,ex,page); true)
        end
    end
end

@testset "Package structure and imports" begin
    Aqua.test_all(ApproximatingSplines)
    @test isnothing(check_no_implicit_imports(ApproximatingSplines))
    @test isnothing(check_no_stale_explicit_imports(ApproximatingSplines))
end
end
