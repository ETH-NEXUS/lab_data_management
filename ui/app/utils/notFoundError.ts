/**
 * Tells whether a failed API request was answered with "404 Not Found".
 *
 * The error comes from `useAPI`, which passes on the error of `$fetch`.
 * That error carries the answer of the backend in `response`.
 *
 * Accepted data examples:
 * - `{ message: '[GET] "/api/inventory/stocks/?page=9": 404 Not Found', response: { status: 404 } }` -> `true`
 * - `{ message: '... 500 Internal Server Error', response: { status: 500 } }` -> `false`
 * - `new Error('Failed to fetch')` (no answer at all, e.g. the network is down) -> `false`
 * - `null` -> `false`
 */
export const isNotFoundError = (error: unknown): boolean => {
  if (!error || typeof error !== 'object') {
    return false
  }

  const response = (error as { response?: unknown }).response
  if (!response || typeof response !== 'object') {
    return false
  }

  return (response as { status?: unknown }).status === 404
}
