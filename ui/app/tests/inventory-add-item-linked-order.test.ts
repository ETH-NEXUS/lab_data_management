/**
 * Tests for the "which order will this stock item be linked to" rule of the check-in window.
 */

import { describe, expect, it } from 'vitest'

import { getLinkedSourceOrderId } from '~/components/inventory/add-item/inventoryAddItemLinkedOrder.utils'

describe('getLinkedSourceOrderId', () => {
  it('returns the order while the form still holds the material of that order', () => {
    const linkedOrderId = getLinkedSourceOrderId({
      appliedSourceOrderId: 130,
      appliedSourceMaterialId: 12,
      selectedMaterialId: 12,
    })

    expect(linkedOrderId).toBe(130)
  })

  it('returns null when no prefill was done', () => {
    const linkedOrderId = getLinkedSourceOrderId({
      appliedSourceOrderId: null,
      appliedSourceMaterialId: null,
      selectedMaterialId: 12,
    })

    expect(linkedOrderId).toBeNull()
  })

  it('returns null when another material is chosen after the prefill', () => {
    const linkedOrderId = getLinkedSourceOrderId({
      appliedSourceOrderId: 130,
      appliedSourceMaterialId: 12,
      selectedMaterialId: 15,
    })

    expect(linkedOrderId).toBeNull()
  })

  it('returns null when the material is emptied after the prefill', () => {
    const linkedOrderId = getLinkedSourceOrderId({
      appliedSourceOrderId: 130,
      appliedSourceMaterialId: 12,
      selectedMaterialId: 0,
    })

    expect(linkedOrderId).toBeNull()
  })
})
