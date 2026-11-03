function [innerCoords,outerCoords] = scoordsnosort(x,CoordTable)
%SCOORDSNOSORT Pulls cross section coordinates from a given x station.
%   Does not sort for descending order. This is a debug function to test
%   input data.
    xCoordinates = CoordTable.LongitudinalPosition;
    yCoordinates = CoordTable.Offset;
    zCoordinates = CoordTable.Height;
    side         = CoordTable.Side;

    outerIndex = (xCoordinates == x) & (side == "Outer");
    innerIndex = (xCoordinates == x) & (side == "Inner");

    yInner = yCoordinates(innerIndex);
    zInner = zCoordinates(innerIndex); 
    yOuter = yCoordinates(outerIndex);
    zOuter = zCoordinates(outerIndex); 
    
    innerCoords = [yInner zInner];
    outerCoords = [yOuter zOuter];
end

