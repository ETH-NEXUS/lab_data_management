/**
 * Tests for recognizing a "404 Not Found" answer in the error of a failed API request.
 */

import { describe, expect, it } from 'vitest'

import { isNotFoundError } from '~/utils/notFoundError'

describe('isNotFoundError', () => {
  it('is true for an error whose answer has status 404', () => {
    const error = Object.assign(new Error('404 Not Found'), { response: { status: 404 } })

    expect(isNotFoundError(error)).toBe(true)
  })

  it('is false for another status', () => {
    const error = Object.assign(new Error('500 Internal Server Error'), { response: { status: 500 } })

    expect(isNotFoundError(error)).toBe(false)
  })

  it('is false when the request got no answer at all', () => {
    expect(isNotFoundError(new Error('Failed to fetch'))).toBe(false)
  })

  it('is false when there is no error', () => {
    expect(isNotFoundError(null)).toBe(false)
    expect(isNotFoundError(undefined)).toBe(false)
  })
})
