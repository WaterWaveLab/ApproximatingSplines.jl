# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Cell observations and conservative transfers use the same compact rows.
function _check_edges(e)
    length(e) >= 2 && all(isfinite,e) && isfinite(last(e)-first(e)) &&
        all(i -> e[i+1] > e[i],1:length(e)-1) ||
        throw(ArgumentError("give strictly increasing finite cell edges of finite span"))
    e
end

function _cell_axis(e::Vector{T},degree,intervals,knots) where T
    _check_edges(e)
    p = _geometry_count(degree,"degree")
    n = length(e)-1
    if isnothing(knots) && isnothing(intervals)
        n > p || throw(ArgumentError(
            "default knots need more cells than the degree on each axis, got $n cells and degree $p"))
        mid = e[1:end-1] + diff(e)/2
        interior = T[mid[i] + sum((mid[k] - mid[i])/p for k in i+1:i+p-1; init=zero(T)) for i in 2:n-p]
        knots = vcat(first(e),interior,last(e))
    end
    _surface_axis(e,n,p,intervals,knots)
end

_cell_design(b,e) = [_cellrow(b,e[i],e[i+1]) for i in 1:length(e)-1]

# Scale both integrals and widths by the survey lengths. This imposes the
# same equality even when the product of the lengths would overflow.
function _axis_mean(b::Basis{T},edges) where T
    a,z = first(edges),last(edges)
    r = _cellrow(b,a,z)
    g = zeros(T,length(b))
    _piece(g,r) .= r.values
    g,diff(edges)/(z-a)
end

function fit_histospline(xedges::AbstractVector{<:Real},yedges::AbstractVector{<:Real},
                         means::AbstractMatrix{<:Real};degree=3,intervals=nothing,
                         knots=nothing,weights=nothing,lambda=0,penalty=:difference,
                         order=2,preserve::Bool=true)
    size(means) == (length(xedges)-1,length(yedges)-1) ||
        throw(DimensionMismatch("give one mean per cell, with x along the first dimension"))
    x,y,f,w = _surface_data(xedges,yedges,means,weights)
    px,py = _axis_pair(degree)
    ix,iy = _axis_pair(intervals)
    kx,ky = _axis_pair(knots)
    bx = _cell_axis(x,px,ix,kx)
    by = _cell_axis(y,py,iy,ky)
    total = if preserve
        ax,dx = _axis_mean(bx,x)
        ay,dy = _axis_mean(by,y)
        target = dot(dx,f,dy)
        isfinite(target) || throw(ArgumentError("rescale depths to a finite mean"))
        (;ax,ay,target,dx,dy)
    end
    _surface_fit(bx,by,_cell_design(bx,x),_cell_design(by,y),f,w,lambda,penalty,order,total)
end

# On a complete equally weighted grid the two thin QR factors suffice.
# For a fixed mean the normal in triangular coordinates is also separable.
function _grid_lsq(X,Y,f::Matrix{T},nx,ny,total,square_weights) where T
    tmp,Rx,cx = _lsq(X,nx,f)
    C,Ry,cy = _lsq(Y,ny,tmp)
    condition = cx*cy
    isfinite(condition) && eps(T)*condition < one(T) ||
        throw(ArgumentError("rank deficient grid at working precision"))
    hx,_ = _influence(Rx,cx,X,zeros(T,nx,0),true)
    hy,_ = _influence(Ry,cy,Y,zeros(T,ny,0),true)
    leverage = hx*hy'
    edf = nx*ny
    if !isnothing(total)
        ax,ay,target = total
        vx,vy = _forward(Rx,ax),_forward(Ry,ay)
        ux = _back(Rx,vx/norm(vx))
        uy = _back(Ry,vy/norm(vy))
        scale = dot(ax,ux)*dot(ay,uy)
        gap = target-dot(ax,C,ay)
        C .+= (gap/scale) .* ux .* uy'
        # Remove the single fixed direction from the smoother diagonal.
        if isnothing(square_weights)
            lx = [abs2(_product(r,ux)) for r in X]
            ly = [abs2(_product(r,uy)) for r in Y]
            leverage .= max.(zero(T),leverage .- lx .* ly')
        elseif any(iszero,square_weights)
            leverage .= .!iszero.(square_weights)
        else
            # In observation coordinates the free subspace has normal
            # proportional to the cell areas divided by sqrt(weight).
            normal = (total.dx .* total.dy') ./ sqrt.(square_weights)
            leverage .= max.(zero(T),one(T) .- abs2.(normal ./ norm(normal)))
        end
        edf -= 1
    end
    C,leverage,T(edf),condition
end

function integral(s::SplineSurface{T},xa::Real,xb::Real,ya::Real,yb::Real) where T
    a,b = _coordinate(s.x,xa),_coordinate(s.x,xb)
    c,d = _coordinate(s.y,ya),_coordinate(s.y,yb)
    (a==b || c==d) && return zero(T)
    r = _cellrow(s.x,min(a,b),max(a,b))
    t = _cellrow(s.y,min(c,d),max(c,d))
    mean = _surface_value(s.coefficients,r.first,r.values,t.first,t.values)
    mean*(b-a)*(d-c)
end

"""
    cell_means(s::Spline, edges)
    cell_means(s::SplineSurface, xedges, yedges)

Return the mean over each interval or rectangle in the units of the fitted
values. Exact cell-average rows follow [Hiemstra et al. (2014)](@cite:Hiemstra2014),
p. 1460, Eq. (47), using the B-spline antiderivative and tensor-product
separation of [de Boor (2001)](@cite:DeBoor2001), Chapter X, p. 127, and
Chapter XVII. Supply strictly increasing finite edges inside the fitted domain.
A periodic profile allows edges beyond its fundamental period. The first
index of a returned matrix runs along x. Multiply by cell widths or areas
and sum to recover the integral over the covered region.

```jldoctest
using ApproximatingSplines
bed = fit_histospline(0:2, 0:2, [1 2; 3 4]; degree=1)
only(cell_means(bed, [0,2], [0,2])) ≈ 2.5
# output
true
```
"""
function cell_means(s::Spline{T},edges::AbstractVector{<:Real}) where T
    e = _check_edges(collect(T,edges))
    if s.basis.periodic
        return [integral(s,e[i],e[i+1])/(e[i+1]-e[i]) for i in 1:length(e)-1]
    end
    [_product(r,s.coefficients) for r in _cell_design(s.basis,e)]
end

# Contract the shorter intermediate array first for a long, narrow survey.
function _grid_means(C,X,Y)
    tmp = [_product(r,col) for r in X, col in eachcol(C)]
    [_product(r,row) for row in eachrow(tmp), r in Y]
end

function cell_means(s::SplineSurface{T},xedges::AbstractVector{<:Real},
                    yedges::AbstractVector{<:Real}) where T
    X = _cell_design(s.x,_check_edges(collect(T,xedges)))
    Y = _cell_design(s.y,_check_edges(collect(T,yedges)))
    C = s.coefficients
    if length(X)*size(C,2) <= size(C,1)*length(Y)
        return _grid_means(C,X,Y)
    end
    permutedims(_grid_means(transpose(C),Y,X))
end
