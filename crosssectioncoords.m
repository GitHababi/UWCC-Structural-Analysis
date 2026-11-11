function [innerCoords,outerCoords] = crosssectioncoords(x,CoordTable)
%CROSSSECTIONCOORDS Pulls cross section coordinates from a given x station.
%   Detailed explanation goes here
    xCoordinates = CoordTable.LongitudinalPosition;
    yCoordinates = CoordTable.Offset;
    zCoordinates = CoordTable.Height;
    side         = CoordTable.Side;

    outerIndex = (xCoordinates == x) & ((side == "Outside"));
    innerIndex = (xCoordinates == x) & ((side == "Inside"));

    [yInner, sortIndex] = sort(yCoordinates(innerIndex), 'descend');
    zInner = zCoordinates(innerIndex); zInner = zInner(sortIndex);
    [yOuter, sortIndex] = sort(yCoordinates(outerIndex), 'descend');
    zOuter = zCoordinates(outerIndex); zOuter = zOuter(sortIndex);
    
    if min(zInner) < 0
        zInner = zInner + abs(min(zInner));
    end
    if min(zOuter) < 0
        zOuter = zOuter + abs(min(zOuter));
    end
    
    innerCoords = [yInner zInner];
    outerCoords = [yOuter zOuter];

end

