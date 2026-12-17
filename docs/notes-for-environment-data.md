# Notes for the environment-data team

Observations from fetching climate values for 5,773 cells through the environment data layer of maniva on 17 December 2026, from a Claude cloud workspace. They are offered as feedback from one heavy use case.

## What worked

- The connector answered 33 requests of up to 200 cells and 10 years each, most of them in under a minute.
- Values from a second, separate request for 60 cells matched the first to the last digit.
- `source_notes` and the header of each answer gave what is needed to cite and describe the data.

## What stood in the way

1. **`scripts/check.py` reported the CHIRPS store as reachable when it was not.** The workspace proxy accepts the connection and then answers every request with `403 request blocked`. The check passed, and `fetch.py` then failed with `error parsing XML: no root element`. A check that reads one small object and looks at the status would catch this.
2. **The daily table is out of reach for an agent in a sandbox.** A result over 3,000 values is saved as a file on the server, and the sandbox cannot open that address. The agent then only has the `total` summary, one row per cell and period. Growing-season windows and the climatrends indices need daily values, so they could not be computed here. A summary by calendar month across years (12 rows per cell) or by a window repeated every year would already allow seasonal analysis within the size limit.
3. **Points must be typed into each call.** The agent cannot pass a file of points, so 5,773 cells meant 30 hand-built calls. Accepting a points file, or a larger limit for the `total` summary, would remove most of the effort.
4. **Two calls sent at the same time failed with a 429 from Hugging Face.** Calls sent one at a time worked. A short retry on the server would hide this.
5. **One call with 200 cells spread over four continents timed out after 230 seconds.** The same cells in two calls of 100 worked. The limits text could mention that widely spread points cost more.
6. **The answer does not echo the coordinates or the cell that was read.** Adding `cell_lat` and `cell_lon` to the `total` summary would let users verify that each point landed where they meant.
